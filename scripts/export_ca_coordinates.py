"""Export alpha-carbon coordinates for a protein from its AlphaFold CIF.

Every run's output goes into its own Output/3D Modeling/{gene}_{UniProt}/
folder, so files for different proteins never mix together and each folder is
identifiable by gene name at a glance. Produces two TSV files, each with a
plddt column (AlphaFold's per-residue confidence, read from the CIF's own
B-factor field) and a patients_within_10A column giving the total COSMIC
patient count summed across all missense mutations whose CA coordinate is
within 10 Angstroms:

  all_ca.tsv       — CA coordinates for every residue
  mutation_ca.tsv  — CA coordinates only at COSMIC missense-mutation positions

For single-fragment proteins, also optionally produces ChimeraX-ready heatmap
scripts (skipped, with a warning, for multi-fragment proteins):

  mutations.defattr    — per-residue patients_within_10A value as a ChimeraX
                          attribute-assignment file (mutation heatmap only)
  mutations_at_residue.defattr
                       — per-residue patient count at that residue's own
                          position only (residue heatmap only)
  mutations_view.cxc   — opens the CIF, loads the attribute file, and colors
                          the cartoon by it (the built-in "Reds" palette by
                          default, auto-scaled to the attribute's true
                          min/max, or log1p-scaled if requested; see
                          mutation_low/mid/high_color below for
                          overriding the scale), with an on-screen color key
                          labeled with the real patient-count values
  mutations_at_residue_view.cxc
                       — the same view for the residue heatmap, colored by the
                          patient count at each residue itself instead of
                          within 10 Angstroms
  plddt_view.cxc     — opens the CIF and colors the cartoon by AlphaFold's
                       own per-residue confidence (pLDDT), using ChimeraX's
                       built-in "alphafold" palette by default (see
                       plddt_low/mid/high_color below for
                       overriding it), with a matching color key
  markers_view.cxc   — opens the CIF with a plain (uncolored) cartoon; only
                       produced when mark_ptm_sites/mark_mutations are on
                       and neither heatmap is

  hotspot_significance.tsv / .defattr / _view.cxc
                     — per-residue hotspot p-value and FDR from a permutation
                       test (hotspot_significance.py; Dr. Piccolo's method),
                       and a heatmap colored by that FDR; with extra seeded
                       structures, also hotspot_significance_by_structure.tsv

Each heatmap is independently opt-in (mutation_heatmap/residue_heatmap/
plddt_heatmap/significance_heatmap); open any .cxc file directly in ChimeraX to see that heatmap with
no manual steps.

mark_ptm_sites additionally marks each known PTM site with a small sphere
(green by default; see ptm_marker_color) at its CA coordinate -- an
independent marker model, not a recoloring. mark_mutations similarly shows
each COSMIC mutation position's side chain as a colored stick (orange by
default; see mutation_marker_color). Both are layered into whichever .cxc
file(s) above get written without overwriting that heatmap's own color at
the marked residue.

Accepts multiple proteins in one run -- run_batch_export() (used for both the
positional CLI arguments below and the app's batch UI) runs run_export() once
per protein, in the same output folder, applying the same options to each.
COSMIC is read and cached once for the whole batch (see
_load_cosmic_dataframe) rather than re-scanned per protein.

Usage:
    uv run scripts/export_ca_coordinates.py P04637
    uv run scripts/export_ca_coordinates.py TP53 EGFR P04637
    uv run scripts/export_ca_coordinates.py P04637 --cosmic path/to/COSMIC.tsv
    uv run scripts/export_ca_coordinates.py P04637 --plddt-heatmap --no-mutation-heatmap
    uv run scripts/export_ca_coordinates.py P04637 --mark-ptm-sites --mark-mutations
    uv run scripts/export_ca_coordinates.py PTEN --significance-heatmap --no-mutation-heatmap
    uv run scripts/export_ca_coordinates.py --custom-cif s1.cif --extra-seed-cif s2.cif s3.cif --significance-heatmap
    uv run scripts/export_ca_coordinates.py P04637 --mutation-source clinvar --mark-ptm-sites --ptm-source psp

Mutation counts come from COSMIC (patients, the default) or ClinVar (submitters)
via --mutation-source; PTM markers come from the PTMD or PhosphoSitePlus Step-1
file via --ptm-source. ClinVar outputs get a clinvar_ filename prefix and scripts
with PhosphoSitePlus markers a psp_ prefix, so no source combination overwrites
another's files in the protein's folder.
"""
from __future__ import annotations

import argparse
import math
import os
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from clinvar_input import DEFAULT_CLINVAR_CLASSES, load_clinvar_counts  # noqa: E402
from hotspot_significance import FDR_THRESHOLD, run_significance  # noqa: E402
from pipeline_utils import (  # noqa: E402
    AA3TO1,
    CLINVAR_INPUT_DIR,
    COSMIC_INPUT_DIR,
    COSMIC_SOMATIC_STATUSES,
    DEFAULT_MUTATION_SOURCE,
    DEFAULT_PTM_SOURCE,
    HEATMAP_OUTPUT_DIRNAME,
    MUTATION_SOURCE_LABELS,
    MUTATION_SOURCES,
    PTM_SOURCES,
    extract_uniprot_from_cif,
    find_canonical_cifs,
    get_plddt_map,
    hotspots_tsv_path,
    input_dir,
    load_first_chain,
    looks_like_uniprot_id,
    project_root,
    resolve_input_file,
)

PROJECT_ROOT = project_root(__file__)
MODELS_ROOT = PROJECT_ROOT / "cif_models"
GENE_CACHE = PROJECT_ROOT / "data" / "cache" / "uniprot_gene_mapping.tsv"
OUTPUT_DIR = PROJECT_ROOT / "Output" / HEATMAP_OUTPUT_DIRNAME
CACHE_DIR = PROJECT_ROOT / "data" / "cache"
_PTM_SOURCE_LABELS = {"ptmd": "PTMD", "psp": "PhosphoSitePlus"}

_AF_API = "https://alphafold.ebi.ac.uk/api/prediction/{uid}"
NEARBY_PATIENT_RADIUS_A = 10.0

# Sentinel default colors for each customizable heatmap/marker. Each heatmap
# scale has three colors -- low, middle (the scale's midpoint) and high. As
# long as a caller's three color kwargs still equal these exact defaults,
# run_export keeps using the real named ChimeraX palette ("Reds"/"alphafold")
# it always used before color customization existed -- these hex values only
# ever appear on screen as a swatch preview (app) and in the color key; the
# moment any of the three differs, run_export switches that heatmap to an
# explicit custom three-color gradient built from the current colors.
MUTATION_DEFAULT_LOW_COLOR = "#FFFFFF"
MUTATION_DEFAULT_MID_COLOR = "#FB6A4A"
MUTATION_DEFAULT_HIGH_COLOR = "#B30000"
PLDDT_DEFAULT_LOW_COLOR = "#FF7D45"
PLDDT_DEFAULT_MID_COLOR = "#FFDB13"
PLDDT_DEFAULT_HIGH_COLOR = "#0053D6"
PTM_MARKER_DEFAULT_COLOR = "green"
MUTATION_MARKER_DEFAULT_COLOR = "orange"


@dataclass
class ExportResult:
    """Everything produced by a CA-coordinate export run."""
    uid: str
    gene: str
    all_ca_df: pd.DataFrame
    mut_ca_df: pd.DataFrame
    all_out: Path
    mut_out: Path
    mutation_defattr_out: Path | None = None
    mutation_chimerax_script_out: Path | None = None
    plddt_chimerax_script_out: Path | None = None
    plain_chimerax_script_out: Path | None = None
    residue_defattr_out: Path | None = None
    residue_chimerax_script_out: Path | None = None
    significance_df: pd.DataFrame | None = None
    significance_out: Path | None = None
    significance_by_structure_out: Path | None = None
    significance_defattr_out: Path | None = None
    significance_chimerax_script_out: Path | None = None


def _download_cif(uid: str, log_cb: Callable[[str], None] = print) -> list[Path]:
    """Fetch CIF file(s) for *uid* from the AlphaFold DB and save to cif_models/{uid}/."""
    log_cb(f"Querying AlphaFold DB for {uid} ...")
    try:
        resp = requests.get(_AF_API.format(uid=uid), timeout=30)
    except requests.RequestException as exc:
        raise RuntimeError(f"AlphaFold API request failed: {exc}") from exc

    if resp.status_code == 404:
        raise ValueError(f"{uid} has no AlphaFold DB entry (404). Check the UniProt accession.")
    resp.raise_for_status()

    records = resp.json()
    if isinstance(records, dict):
        records = [records]

    # Keep only canonical records — isoforms have uniprotAccession like "P11362-9"
    canonical = [r for r in records if r.get("uniprotAccession") == uid]
    if not canonical:
        raise ValueError(f"AlphaFold DB returned no canonical model for {uid} (isoform-only).")

    out_dir = MODELS_ROOT / uid
    out_dir.mkdir(parents=True, exist_ok=True)

    downloaded: list[Path] = []
    with requests.Session() as session:
        session.headers.update({"User-Agent": "export-ca-coordinates/1.0"})
        for record in canonical:
            cif_url = record.get("cifUrl") or record.get("cif_url", "")
            if not cif_url:
                # Fall back to scanning all string values for a .cif URL
                cif_url = next(
                    (v for v in record.values() if isinstance(v, str) and ".cif" in v.lower()),
                    "",
                )
            if not cif_url:
                continue

            filename = cif_url.split("/")[-1]
            dest = out_dir / filename
            if dest.exists() and dest.stat().st_size > 0:
                log_cb(f"  Already downloaded: {filename}")
                downloaded.append(dest)
                continue

            log_cb(f"  Downloading {filename} ...")
            backoff = 1.6
            for attempt in range(4):
                with session.get(cif_url, stream=True, timeout=90) as r:
                    if r.status_code == 200:
                        tmp = dest.with_suffix(dest.suffix + ".part")
                        with open(tmp, "wb") as f:
                            for chunk in r.iter_content(chunk_size=256 * 1024):
                                if chunk:
                                    f.write(chunk)
                        os.replace(tmp, dest)
                        downloaded.append(dest)
                        break
                    time.sleep(backoff ** attempt)
            else:
                log_cb(f"  Warning: failed to download {cif_url}")

    return downloaded


def _load_ca_from_cif(cif_file: Path) -> list[dict]:
    """Extract alpha-carbon coordinates and pLDDT from a CIF file as a list
    of {residue, position, x, y, z, plddt} dicts.

    AlphaFold CIFs carry per-residue pLDDT confidence in the standard
    B-factor field -- load_first_chain already surfaces it as each atom's
    own b_factor, same as pipeline_utils.get_plddt_map reads it elsewhere.
    """
    chain = load_first_chain(cif_file)
    if chain is None:
        return []

    ca_mask = chain.atom_name == "CA"
    ca_atoms = chain[ca_mask]

    rows = []
    for i in range(len(ca_atoms)):
        one_letter = AA3TO1.get(str(ca_atoms.res_name[i]), "X")
        x, y, z = ca_atoms.coord[i]
        rows.append({
            "residue": one_letter,
            "position": int(ca_atoms.res_id[i]),
            "x": round(float(x), 3),
            "y": round(float(y), 3),
            "z": round(float(z), 3),
            "plddt": round(float(ca_atoms.b_factor[i]), 1),
        })
    return rows


def _lookup_gene(uniprot_id: str, log_cb: Callable[[str], None] = print) -> str | None:
    """Return gene symbol for *uniprot_id*, checking the local cache first."""
    if GENE_CACHE.exists():
        df = pd.read_csv(GENE_CACHE, sep="\t", dtype=str, keep_default_na=False)
        id_col = "UniProt" if "UniProt" in df.columns else "uniprot_id"
        hits = df[df[id_col] == uniprot_id]
        if not hits.empty:
            gene = hits.iloc[0]["gene"]
            if gene:
                return gene

    log_cb(f"Gene not found in cache — querying UniProt API for {uniprot_id}...")
    try:
        resp = requests.get(
            f"https://rest.uniprot.org/uniprotkb/{uniprot_id}",
            params={"format": "tsv", "fields": "gene_names,protein_name"},
            timeout=15,
        )
        resp.raise_for_status()
        lines = [l for l in resp.text.strip().splitlines() if l]
        if len(lines) >= 2:
            fields = lines[1].split("\t")
            # Detect deleted/merged entries
            protein_name = fields[1].strip() if len(fields) > 1 else ""
            if protein_name.lower() == "deleted":
                raise ValueError(
                    f"UniProt entry {uniprot_id} has been deleted from the database. "
                    "Check whether it was merged into another accession at https://www.uniprot.org"
                )
            gene_field = fields[0].strip()
            gene = gene_field.split()[0] if gene_field else None
            if gene:
                return gene
            raise ValueError(
                f"UniProt entry {uniprot_id} has no gene symbol. "
                "Provide the gene name directly."
            )
    except ValueError:
        raise
    except Exception as exc:
        log_cb(f"  UniProt API error: {exc}")
    return None


def _lookup_uniprot_from_gene(gene: str, log_cb: Callable[[str], None] = print) -> str | None:
    """Return the reviewed human UniProt accession for *gene*, or None if not
    found. The reverse of _lookup_gene — lets a gene symbol be given on its
    own, with the UniProt accession resolved automatically.
    """
    log_cb(f"Looking up UniProt accession for gene {gene} ...")
    try:
        resp = requests.get(
            "https://rest.uniprot.org/uniprotkb/search",
            params={
                "query": f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true",
                "fields": "accession",
                "format": "tsv",
                "size": 1,
            },
            timeout=15,
        )
        resp.raise_for_status()
        lines = [l for l in resp.text.strip().splitlines() if l]
        if len(lines) >= 2:
            accession = lines[1].split("\t")[0].strip()
            if accession:
                return accession
    except Exception as exc:
        log_cb(f"  UniProt API error: {exc}")
    return None


def check_alphafold_entry(uid: str, log_cb: Callable[[str], None] = print) -> tuple[bool, int]:
    """Query AlphaFold DB's prediction metadata for *uid* -- the same
    endpoint _download_cif uses -- WITHOUT downloading any structure/PAE
    file, just to confirm a canonical entry exists and count its fragments.

    Returns (exists, fragment_count); fragment_count is 0 when exists is
    False. Raises RuntimeError on a network failure (the caller decides how
    to surface that -- see resolve_and_check_protein).
    """
    log_cb(f"Checking AlphaFold DB for {uid} ...")
    try:
        resp = requests.get(_AF_API.format(uid=uid), timeout=15)
    except requests.RequestException as exc:
        raise RuntimeError(f"AlphaFold API request failed: {exc}") from exc
    if resp.status_code == 404:
        return False, 0
    resp.raise_for_status()
    records = resp.json()
    if isinstance(records, dict):
        records = [records]
    canonical = [r for r in records if r.get("uniprotAccession") == uid]
    return bool(canonical), len(canonical)


def resolve_and_check_protein(token: str, log_cb: Callable[[str], None] = print) -> dict:
    """Resolve *token* (a gene symbol or UniProt accession) to a (gene,
    uniprot) pair and confirm AlphaFold DB has a canonical entry for it,
    without downloading anything -- for validating a batch-list entry (the
    app's Proteins list) up front, before committing to it, the same
    "catch bad input immediately" philosophy as Radius Sweep's own gene
    picker (see ui/analysis_tools_tab.py's _add_radius_gene).

    Never raises -- every failure mode (unresolvable token, deleted UniProt
    entry, no AlphaFold DB record, network error) is reported through the
    returned dict instead, so a caller running this off the main thread
    doesn't need to catch exceptions from several different failure points.

    Returns {"ok": bool, "gene": str | None, "uniprot": str | None,
    "fragment_count": int, "error": str | None}. When ok is True,
    fragment_count > 1 means the protein spans multiple AlphaFold
    fragments -- run_export still exports coordinates for all of them, but
    skips ChimeraX heatmap/marker generation (single-fragment only).
    """
    token = token.strip()
    if not token:
        return {"ok": False, "gene": None, "uniprot": None, "fragment_count": 0,
                "error": "Enter a gene symbol or UniProt accession."}

    try:
        if looks_like_uniprot_id(token):
            uid = token.upper()
            gene = _lookup_gene(uid, log_cb)
            if gene is None:
                return {"ok": False, "gene": None, "uniprot": None, "fragment_count": 0,
                        "error": f"Could not resolve a gene symbol for {uid}."}
        else:
            gene = token.upper()
            resolved_uid = _lookup_uniprot_from_gene(gene, log_cb)
            if resolved_uid is None:
                return {"ok": False, "gene": None, "uniprot": None, "fragment_count": 0,
                        "error": f"Could not find a reviewed human UniProt accession for "
                                 f"gene '{gene}'."}
            uid = resolved_uid.upper()

        exists, fragment_count = check_alphafold_entry(uid, log_cb)
    except (ValueError, RuntimeError) as exc:
        return {"ok": False, "gene": None, "uniprot": None, "fragment_count": 0, "error": str(exc)}

    if not exists:
        return {"ok": False, "gene": None, "uniprot": None, "fragment_count": 0,
                "error": f"{uid} has no AlphaFold DB entry (404). Check the accession."}

    return {"ok": True, "gene": gene, "uniprot": uid, "fragment_count": fragment_count, "error": None}


_cosmic_df_cache: dict[str, pd.DataFrame] = {}


def _load_cosmic_dataframe(cosmic_file: Path) -> pd.DataFrame:
    """Load COSMIC's relevant columns, cached by resolved path.

    COSMIC's Mutant Census file is huge (hundreds of MB); a batch export
    scanning many genes should only pay that read-and-parse cost once,
    rather than once per protein.
    """
    key = str(Path(cosmic_file).resolve())
    if key not in _cosmic_df_cache:
        cols = ["GENE_SYMBOL", "MUTATION_AA", "COSMIC_SAMPLE_ID", "MUTATION_SOMATIC_STATUS"]
        _cosmic_df_cache[key] = pd.read_csv(cosmic_file, sep="\t", usecols=cols, low_memory=False)
    return _cosmic_df_cache[key]


def _load_cosmic_mutations(
    gene: str, cosmic_file: Path, log_cb: Callable[[str], None] = print,
) -> tuple[dict[int, list[str]], dict[int, int]]:
    """Load somatic missense mutations from COSMIC for a single gene.

    Returns position-level dicts: {pos: [mutations]} and {pos: patient_count}.
    """
    log_cb(f"Scanning COSMIC for gene {gene} ...")
    df = _load_cosmic_dataframe(cosmic_file)
    df = df[df["GENE_SYMBOL"] == gene].copy()
    df = df[df["MUTATION_SOMATIC_STATUS"].isin(COSMIC_SOMATIC_STATUSES)].copy()
    df["aa_change"] = df["MUTATION_AA"].str.replace(r"^p\.", "", regex=True)
    df = df[df["aa_change"].str.match(r"^[A-Z]\d+[A-Z]$", na=False)].copy()
    # Synonymous changes (e.g. P100P) aren't missense -- excluded, as Step 1 does
    df = df[df["aa_change"].str[0] != df["aa_change"].str[-1]].copy()

    agg = (
        df.groupby("aa_change")["COSMIC_SAMPLE_ID"]
        .nunique()
        .reset_index(name="patients")
    )

    pos_mutations: dict[int, list[str]] = {}
    pos_patients: dict[int, int] = {}
    for _, row in agg.iterrows():
        mut = str(row["aa_change"])
        m = re.match(r"[A-Z](\d+)[A-Z]", mut)
        if not m:
            continue
        pos = int(m.group(1))
        pos_mutations.setdefault(pos, []).append(mut)
        pos_patients[pos] = pos_patients.get(pos, 0) + int(row["patients"])

    return pos_mutations, pos_patients


_clinvar_counts_cache: dict[tuple, pd.DataFrame] = {}


def _load_clinvar_mutations(
    gene: str, clinvar_file: Path, classes=DEFAULT_CLINVAR_CLASSES, log_cb: Callable[[str], None] = print,
) -> tuple[dict[int, list[str]], dict[int, int]]:
    """Load ClinVar missense variants for a single gene, in the same shape as
    _load_cosmic_mutations: {pos: [mutations]} and {pos: count}. The count is
    ClinVar's submitter count (what the pipeline's ClinVar source uses in place
    of COSMIC's patient count), over the selected classification *classes*.

    The per-(gene, change) table is cached per (file, classes) so a batch export
    pays the groupby over ClinVar's millions of rows only once.
    """
    log_cb(f"Scanning ClinVar for gene {gene} ...")
    key = (str(Path(clinvar_file).resolve()), tuple(sorted(classes)))
    if key not in _clinvar_counts_cache:
        _clinvar_counts_cache[key], _totals = load_clinvar_counts(Path(clinvar_file), CACHE_DIR, classes)
    counts = _clinvar_counts_cache[key]
    counts = counts[counts["gene"] == gene]

    pos_mutations: dict[int, list[str]] = {}
    pos_patients: dict[int, int] = {}
    for mut, cases in zip(counts["aa_change"], counts["affected_cases"]):
        m = re.match(r"[A-Z](\d+)[A-Z]$", str(mut))
        if not m:
            continue
        pos = int(m.group(1))
        pos_mutations.setdefault(pos, []).append(str(mut))
        pos_patients[pos] = pos_patients.get(pos, 0) + int(cases)

    return pos_mutations, pos_patients


def _compute_patients_within_radius(
    ca_df: pd.DataFrame,
    pos_patients: dict[int, int],
    radius: float = NEARBY_PATIENT_RADIUS_A,
) -> dict[int, int]:
    """For every residue in *ca_df*, sum COSMIC patient counts across all mutation
    positions in *pos_patients* whose CA coordinate is within *radius* Angstroms
    (inclusive), matching the <= cutoff convention used elsewhere in the pipeline.
    A mutation at the residue's own position (distance 0) counts toward its own total.
    """
    if not pos_patients:
        return {int(p): 0 for p in ca_df["position"]}

    mut_rows = ca_df[ca_df["position"].isin(pos_patients)]
    if mut_rows.empty:
        return {int(p): 0 for p in ca_df["position"]}

    mut_coords = mut_rows[["x", "y", "z"]].to_numpy()
    mut_counts = np.array([pos_patients[int(p)] for p in mut_rows["position"]])

    all_coords = ca_df[["x", "y", "z"]].to_numpy()
    dists = np.linalg.norm(all_coords[:, None, :] - mut_coords[None, :, :], axis=2)
    totals = (dists <= radius) @ mut_counts

    return {int(pos): int(total) for pos, total in zip(ca_df["position"], totals)}


def load_ptm_positions(
    uniprot: str, ptm_source: str = DEFAULT_PTM_SOURCE,
    mutation_source: str = DEFAULT_MUTATION_SOURCE, log_cb: Callable[[str], None] = print,
) -> list[tuple[int, str]]:
    """Load (position, raw PTM token) pairs for *uniprot* from the pipeline's
    Step-1 hotspot TSV for *ptm_source* ("ptmd" or "psp"), e.g.
    [(15, "S15:Phosphorylation"), ...].

    The Step-1 file is per (PTM source, mutation source). The one matching
    *mutation_source* is tried first; if it is missing or has no row for this
    protein, the other mutation source's file for the same PTM source is used,
    since the PTM sites themselves don't depend on which mutations were counted.

    Returns an empty list (after logging why through *log_cb*) if neither file
    has a row for this protein.
    """
    label = _PTM_SOURCE_LABELS[ptm_source]
    order = [mutation_source] + [m for m in MUTATION_SOURCES if m != mutation_source]
    found_file = False
    row = None
    for source in order:
        path = hotspots_tsv_path(PROJECT_ROOT, "ptm-proximity", ptm_source, source)
        if not path.exists():
            continue
        found_file = True
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        rows = df[df["uniprot_id"] == uniprot]
        if rows.empty:
            continue
        row = rows.iloc[0]
        if source != mutation_source:
            log_cb(f"  Using {path.name} for the {label} PTM sites (no {MUTATION_SOURCE_LABELS[mutation_source]} "
                   f"Step-1 file has this protein).")
        break
    if row is None:
        if found_file:
            log_cb(f"  {uniprot} has no {label} PTM sites in the pipeline's Step-1 data.")
        else:
            log_cb(f"  No {label} Step-1 data found -- run the pipeline's Step 1 with PTM source "
                   f"{label} first.")
        return []

    positions: list[tuple[int, str]] = []
    for token in str(row.get("ptms_on_protein", "")).split(";"):
        token = token.strip()
        m = re.search(r"[A-Z](\d+)", token)
        if m:
            positions.append((int(m.group(1)), token))
    return positions


def build_ptm_marker_lines(
    ca_df: pd.DataFrame, ptm_positions: list[tuple[int, str]],
    radius: float = 1.2, color: str = "green",
) -> list[str]:
    """Build one ChimeraX `shape sphere` command per PTM position, marking its
    CA coordinate with an independent sphere model rather than recoloring the
    residue -- so it can be layered on top of any heatmap (or a plain
    cartoon) without overwriting that heatmap's own color at that residue.

    PTM positions with no matching CA coordinate in *ca_df* (e.g. outside the
    exported fragment) are silently skipped.
    """
    coords = {int(row["position"]): (row["x"], row["y"], row["z"]) for _, row in ca_df.iterrows()}
    lines = []
    for pos, token in ptm_positions:
        coord = coords.get(pos)
        if coord is None:
            continue
        x, y, z = coord
        name = re.sub(r"[^\w]+", "_", token).strip("_") or f"ptm_{pos}"
        lines.append(f"shape sphere radius {radius:g} center {x:g},{y:g},{z:g} color {color} name {name}")
    return lines


def build_mutation_marker_lines(
    positions: list[int], chain_id: str = "A", color: str = "orange",
) -> list[str]:
    """Build ChimeraX commands that show each mutation position's side chain
    as a colored stick.

    Unlike PTM markers (independent `shape sphere` models with no connection
    to the real structure), this reveals and restyles the residue's actual
    side-chain atoms -- simpler since ChimeraX resolves the geometry itself
    from the residue spec, no CA-coordinate math needed. `target ab`
    restricts the coloring to atoms/bonds only ("c"/"r" would be cartoons),
    so it never overwrites a heatmap's own cartoon color at that residue.
    "sidechain" (not "sideonly") is used specifically because it includes the
    CA atom, which keeps the stick visually connected to the backbone.
    """
    lines = []
    for pos in sorted(set(int(p) for p in positions)):
        spec = f"/{chain_id}:{pos} & sidechain"
        lines.append(f"show {spec} atoms")
        lines.append(f"style {spec} stick")
        lines.append(f"color {spec} {color} target ab")
    return lines


def build_confidence_dim_lines(plddt_map: dict[int, float], chain_id: str = "A") -> list[str]:
    """Build ChimeraX `transparency` commands that dim each residue's cartoon
    in proportion to how low its pLDDT confidence is: transparency percent =
    100 - pLDDT, so a low-confidence hotspot still shows its mutation-heatmap
    color (still "how much"), but fades toward invisible rather than being
    trusted at face value the way a fully-opaque residue would be.

    There's no ChimeraX "transparency byattribute" command (unlike `color
    byattribute`), so this sets it explicitly per residue. `target c`
    restricts it to the cartoon only, leaving any atom-level markers (PTM
    spheres, mutation sticks) fully opaque and unaffected.
    """
    lines = []
    for pos, plddt in sorted(plddt_map.items()):
        pct = max(0, min(100, round(100 - plddt)))
        lines.append(f"transparency /{chain_id}:{pos} {pct} target c")
    return lines


def write_defattr_file(
    ca_df: pd.DataFrame, out_path: Path, chain_id: str = "A",
    attr_name: str = "patients_within_10A",
) -> Path:
    """Write a ChimeraX attribute-assignment file (.defattr) with one
    per-residue value: https://www.cgl.ucsf.edu/chimerax/docs/user/formats/defattr.html

    Each data line needs a leading tab before the residue spec (ChimeraX's
    parser rejects a line missing it), and the residue spec needs a leading
    "/" before the chain letter (bare "A:1" is rejected as "Bad atom specifier").
    """
    lines = [f"attribute: {attr_name}", "recipient: residues", "#"]
    for _, row in ca_df.iterrows():
        lines.append(f"\t/{chain_id}:{int(row['position'])}\t{row[attr_name]}")
    # newline="\n" forces LF-only line endings (matching ChimeraX's own
    # shipped .defattr files) instead of write_text()'s default platform
    # translation, which would write CRLF on Windows.
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return out_path


def write_chimerax_script(
    cif_path: Path, defattr_path: Path, out_path: Path,
    attr_name: str = "patients_within_10A",
    value_range: tuple[float, float] | None = None,
    palette: str = "Reds",
    extra_lines: list[str] = (),
    lighting: str = "soft",
) -> Path:
    """Write a ChimeraX command script (.cxc) that opens *cif_path*, loads the
    attribute data from *defattr_path*, and colors the cartoon by it as a
    heatmap. Open directly in ChimeraX to reproduce the view with no manual steps.

    *palette* defaults to "Reds" (sequential, light-to-dark) rather than a
    diverging scale, since mutation density has no meaningful zero-midpoint --
    every value is "how much", not "which direction".

    *value_range*, if given, clamps ChimeraX's `range` instead of auto-scaling
    to the true min/max: COSMIC patient counts are heavily right-skewed, so an
    unclamped range lets one hotspot outlier crush every other residue into
    the lightest color.

    *extra_lines*, if given, are inserted after the coloring command and
    before the final lighting command -- used to layer independent
    (non-recoloring) markers like PTM-site spheres on top of the heatmap.

    *lighting* defaults to "soft" (ambient-only, depends entirely on 64-way
    ambient shadowing for depth/edge definition), but callers that also apply
    per-residue transparency (see build_confidence_dim_lines) should pass
    "simple" instead: ChimeraX's ambient shadow computation doesn't handle
    transparent geometry correctly, and once any part of the model is
    transparent the *whole* model's shadows can break, leaving even opaque
    residues flatly lit at full ambient intensity with no edge definition
    ("blinding" and hard to read). "simple" uses real directional key/fill
    lights instead, which don't have this failure mode.
    """
    range_clause = f" range {value_range[0]:g},{value_range[1]:g}" if value_range else ""
    lines = [
        f'open "{cif_path}"',
        f'open "{defattr_path}"',
        "hide atoms",
        "cartoon",
        f"color byattribute r:{attr_name} #1 palette {palette} target c noValueColor gray{range_clause}",
        *extra_lines,
        f"lighting {lighting}",
    ]
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return out_path


_MUTATION_KEY_PALETTE = "Reds"  # write_chimerax_script's own default -- the real 3D coloring, unaffected by the key


def build_mutation_key_lines(
    max_val: float, log_scale: bool, low_color: str, mid_color: str, high_color: str,
    title_base: str = "Patients within 10 Å",
) -> list[str]:
    """Build ChimeraX `key`/`2dlabels` command lines for the mutation
    heatmap's on-screen color key: a 3-color gradient from *low_color*
    (labeled "0") through *mid_color* (labeled the scale's midpoint) to
    *high_color* (labeled the true max).

    Always built from an explicit color list -- never a named palette,
    even when the heatmap's actual 3D coloring is using the default "Reds"
    palette unmodified (see run_export). An earlier version named the
    palette directly and gave its 3 middle color:label pairs blank labels
    (`key Reds :0 : : : :915`), matching ChimeraX's documented syntax for
    an unlabeled stop -- but at least one real protein rendered that as
    garbled, overlapping digits in the middle of the key instead of the
    intended blanks (root cause unconfirmed: it did NOT reproduce on every
    protein tested, so it may be a rendering/spacing quirk tied to specific
    label lengths or key-box sizing rather than the blank-label syntax
    itself being unsupported). Regardless of the exact cause, every stop
    here gets a real label (no blanks), and there are only 3 of them, spread
    evenly across the key.

    *max_val* is the true max of whichever column got colored (`color
    byattribute` auto-scales to it, since no explicit --range is ever
    passed in write_chimerax_script); when *log_scale* is set it's already
    log1p-transformed, so the label is converted back to a raw patient
    count via expm1 so the key reads in the same units as the data instead
    of exposing the log transform to the viewer. The middle label is the
    count at the scale's midpoint -- half the max on a linear scale, and
    expm1(half the log max) on a log scale. *title_base* names what the
    counts are (the residue heatmap passes "Patients at residue").
    """
    title = f"{title_base} (log scale)" if log_scale else title_base
    if log_scale:
        hi_label = f"{round(float(np.expm1(max_val))):g}"
        mid_label = f"{round(float(np.expm1(max_val / 2))):g}"
    else:
        hi_label = f"{max_val:g}"
        mid_label = f"{round(max_val / 2, 1):g}"
    return [
        f"key {low_color}:0 {mid_color}:{mid_label} {high_color}:{hi_label}",
        f'2dlabels text "{title}" xpos 0.7 ypos 0.135 size 14',
    ]


def write_plddt_chimerax_script(
    cif_path: Path, out_path: Path, palette: str = "alphafold", extra_lines: list[str] = (),
    value_range: tuple[float, float] | None = None,
) -> Path:
    """Write a ChimeraX command script (.cxc) that opens *cif_path* and colors
    the cartoon by pLDDT confidence.

    No defattr file is needed: AlphaFold CIFs already carry the per-residue
    pLDDT score in the standard B-factor field, read directly via
    `color bfactor`.

    *palette* defaults to ChimeraX's own built-in "alphafold" palette (the
    same scheme the AlphaFold DB itself uses); pass a custom "low:mid:high"
    color list instead to override it (see run_export).

    *value_range*, if given, pins the palette's ends to those values instead
    of the structure's own lowest/highest pLDDT -- run_export passes (0, 100)
    with a custom palette, so its colors mean the same on every protein and
    match the key's 0/50/100 labels. (The named "alphafold" palette carries
    its own fixed values.)

    *extra_lines*, if given, are inserted after the coloring command and
    before the final lighting command -- see write_chimerax_script.
    """
    lines = [
        f'open "{cif_path}"',
        "hide atoms",
        "cartoon",
        f"color bfactor #1 palette {palette}"
        + (f" range {value_range[0]:g},{value_range[1]:g}" if value_range else ""),
        *extra_lines,
        "lighting soft",
    ]
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return out_path


_PLDDT_KEY_PALETTE = "alphafold"  # write_plddt_chimerax_script's own default -- the real 3D coloring, unaffected by the key


def build_plddt_key_lines(low_color: str, mid_color: str, high_color: str) -> list[str]:
    """Build ChimeraX `key`/`2dlabels` command lines for the pLDDT heatmap's
    on-screen color key: a 3-color gradient from *low_color* (labeled "0")
    through *mid_color* ("50") to *high_color* ("100") -- pLDDT's fixed
    full range.

    Always built from an explicit color list -- never the named
    "alphafold" palette, even when the heatmap's actual 3D coloring is
    using it unmodified (see run_export). See build_mutation_key_lines's
    docstring for why: a named-palette key with blank middle labels was
    observed to render garbled overlapping digits on at least one protein.
    Every stop here gets a real label, and there are only 3.
    """
    return [
        f"key {low_color}:0 {mid_color}:50 {high_color}:100",
        '2dlabels text "AlphaFold confidence (pLDDT)" xpos 0.7 ypos 0.135 size 14',
    ]


def write_plain_chimerax_script(cif_path: Path, out_path: Path, extra_lines: list[str] = ()) -> Path:
    """Write a ChimeraX command script (.cxc) that opens *cif_path* and shows
    a plain cartoon with no heatmap coloring -- used when PTM-site markers
    are requested but neither heatmap is.
    """
    lines = [
        f'open "{cif_path}"',
        "hide atoms",
        "cartoon",
        *extra_lines,
        "lighting soft",
    ]
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return out_path


# Hotspot-significance heatmap: residues are colored by -log10(FDR) -- or, with
# significance_metric="pvalue", -log10(raw p-value) -- on a fixed scale, so the
# colors mean the same thing on every protein. Everything not significant
# (>= 0.05) is white; significant residues run from light red at 0.05 to dark
# red at 0.0001 -- the smallest p-value 9,999 shuffles can give.
SIGNIFICANCE_METRICS = ("fdr", "pvalue")
SIGNIFICANCE_ATTR = "hotspot_neg_log10_fdr"
_SIG_METRIC_INFO = {  # metric -> (summary column, defattr attribute, file suffix, key title)
    "fdr": ("hotspot_fdr", SIGNIFICANCE_ATTR, "", "Hotspot FDR"),
    "pvalue": ("hotspot_pvalue", "hotspot_neg_log10_pvalue", "_pvalue", "Hotspot p-value"),
}
_SIG_THRESHOLD = -math.log10(FDR_THRESHOLD)  # 1.301
_SIG_STOPS = (  # (-log10 FDR, color, key label)
    (_SIG_THRESHOLD, "#FCBBA1", "0.05"),
    (-math.log10(0.002), "#EF3B2C", "0.002"),
    (4.0, "#99000D", "0.0001"),
)


def _seed_labels(cif_paths: list[Path]) -> list:
    """A label per structure for the significance tables: the number in a
    "seed<N>" part of the file name (AlphaFold Server's naming), else 1..N in
    the order given."""
    found = [re.search(r"seed[_-]?(\d+)", p.name, re.IGNORECASE) for p in cif_paths]
    labels = [int(m.group(1)) for m in found if m]
    if len(labels) == len(cif_paths) and len(set(labels)) == len(labels):
        return labels
    return list(range(1, len(cif_paths) + 1))


def _load_seed_structure(cif_path: Path, positions: list[int]) -> pd.DataFrame:
    """CA table for an extra structure of the same protein, checked to cover
    exactly the residue *positions* of the main structure."""
    if not cif_path.exists():
        raise ValueError(f"CIF file not found: {cif_path}")
    df = (
        pd.DataFrame(_load_ca_from_cif(cif_path), columns=["residue", "position", "x", "y", "z", "plddt"])
        .drop_duplicates(subset=["position"], keep="first")
        .sort_values("position")
        .reset_index(drop=True)
    )
    if df["position"].tolist() != list(positions):
        raise ValueError(
            f"{cif_path.name} doesn't have the same residues as the main structure "
            f"({len(df)} vs {len(positions)} CA atoms) -- every structure must be the same protein."
        )
    return df


def build_significance_key_lines(metric: str = "fdr") -> list[str]:
    """On-screen color key for the significance heatmap, labeled in FDR or p-value."""
    stops = " ".join(f"{color}:{label}" for _v, color, label in _SIG_STOPS)
    title = _SIG_METRIC_INFO[metric][3]
    return [
        f"key #FFFFFF:n.s. {stops}",
        f'2dlabels text "{title} (permutation test, 10 Å)" xpos 0.7 ypos 0.135 size 14',
    ]


def significance_palette() -> str:
    """ChimeraX value,color palette for -log10(FDR): white up to the 0.05
    threshold, then a red ramp. Values past either end take the end color."""
    stops = [f"0,#FFFFFF:{_SIG_THRESHOLD:.4f},#FFFFFF"]
    first = True
    for value, color, _label in _SIG_STOPS:
        # nudge the first red stop just past the threshold, so the step is sharp
        stops.append(f"{value + 0.0001 if first else value:.4f},{color}")
        first = False
    return ":".join(stops)


def _resolve_mutation_file(mutation_source: str, cosmic_file: Path | None, clinvar_file: Path | None) -> Path:
    """The input file for *mutation_source*: the caller's path if given, else the
    one in its data/input folder."""
    if mutation_source == "clinvar":
        if clinvar_file is None:
            clinvar_file = resolve_input_file(input_dir(PROJECT_ROOT, CLINVAR_INPUT_DIR), (".txt", ".gz"))
        return Path(clinvar_file)
    if cosmic_file is None:
        cosmic_file = resolve_input_file(input_dir(PROJECT_ROOT, COSMIC_INPUT_DIR), (".tsv",))
    return Path(cosmic_file)


def run_export(
    uniprot: str | None = None,
    gene: str | None = None,
    cosmic_file: Path | None = None,
    output_dir: Path = OUTPUT_DIR,
    custom_cif_path: Path | None = None,
    mutation_heatmap: bool = True,
    plddt_heatmap: bool = False,
    mark_ptm_sites: bool = False,
    mark_mutations: bool = False,
    log_scale: bool = False,
    dim_low_confidence: bool = False,
    mutation_low_color: str = MUTATION_DEFAULT_LOW_COLOR,
    mutation_mid_color: str = MUTATION_DEFAULT_MID_COLOR,
    mutation_high_color: str = MUTATION_DEFAULT_HIGH_COLOR,
    plddt_low_color: str = PLDDT_DEFAULT_LOW_COLOR,
    plddt_mid_color: str = PLDDT_DEFAULT_MID_COLOR,
    plddt_high_color: str = PLDDT_DEFAULT_HIGH_COLOR,
    ptm_marker_color: str = PTM_MARKER_DEFAULT_COLOR,
    mutation_marker_color: str = MUTATION_MARKER_DEFAULT_COLOR,
    residue_heatmap: bool = False,
    ptm_source: str = DEFAULT_PTM_SOURCE,
    mutation_source: str = DEFAULT_MUTATION_SOURCE,
    clinvar_file: Path | None = None,
    clinvar_classes=DEFAULT_CLINVAR_CLASSES,
    significance_heatmap: bool = False,
    significance_metric: str = "fdr",
    extra_seed_cif_paths: list[Path] | tuple = (),
    log_cb: Callable[[str], None] = print,
) -> ExportResult:
    """Export CA coordinates (all residues + mutation positions) for a protein.

    Either *uniprot* or *gene* must be given; if *uniprot* is omitted, the
    UniProt accession is resolved from *gene* via a live UniProt API lookup
    -- unless *custom_cif_path* is given and the CIF carries embedded UniProt
    metadata, in which case that's tried first (see *custom_cif_path* below).

    *custom_cif_path*, if given, uses that CIF file directly as the
    structure instead of the AlphaFold DB model in cif_models/{uid}/ (never
    downloading anything) -- for a structure the caller generated themselves,
    e.g. a seeded AlphaFold Server prediction from the CIF Variance tool's
    "Generate AlphaFold Seeds JSON" option. Since it's always exactly one
    file, it's also always treated as single-fragment, so the "multi-fragment
    proteins skip ChimeraX files" restriction below never applies to it.
    Nothing is copied into cif_models/ -- that cache is reserved for the real
    canonical AlphaFold DB model other pipeline tools expect to find there by
    its own naming convention, so mixing in an arbitrary custom seed's file
    under that same accession would corrupt what that cache means to every
    other tool that reads it.

    *mutation_heatmap*/*residue_heatmap*/*plddt_heatmap* independently control
    which ChimeraX heatmap script(s) get written (single-fragment proteins
    only -- see step 8 below). The mutation heatmap colors each residue by the
    patients within 10 Angstroms of it (patients_within_10A); the residue
    heatmap colors it by the patients whose mutation is at that residue's own
    position only (patients_at_residue, zero where nothing is mutated), written
    as its own mutations_at_residue.defattr / mutations_at_residue_view.cxc.
    *log_scale* affects both of those: if True, each is colored by log1p of its
    count instead of the raw count, under a separate "..._log" attribute name
    -- see write_chimerax_script's docstring for why this can help with
    heavily right-skewed patient counts.

    *mutation_source* ("cosmic" or "clinvar") picks where the mutation counts
    come from: COSMIC's Mutant Census (*cosmic_file*, counting distinct patient
    samples) or ClinVar's variant_summary (*clinvar_file*, restricted to
    *clinvar_classes* and counting submitters, like the pipeline's ClinVar
    source). Both default to the file in their data/input folder. ClinVar runs
    write clinvar_-prefixed files so they never overwrite a COSMIC run's. The
    count columns keep their patients_* names for either source.

    *ptm_source* ("ptmd" or "psp") picks which Step-1 PTM data the PTM-site
    markers come from; with PhosphoSitePlus markers the scripts are written
    with a psp_ prefix so they don't overwrite PTMD-marked ones.

    *mark_ptm_sites*, if True, marks each known PTM site (from the pipeline's
    intermediate PTM/mutation-hotspot TSV) with a small green sphere at its CA
    coordinate in whichever heatmap script(s) get written -- or its own plain
    (uncolored) script if neither heatmap is requested. See
    build_ptm_marker_lines's docstring for why this is a separate marker
    rather than a recoloring.

    *mark_mutations*, if True, similarly shows each COSMIC mutation position's
    side chain as an orange stick -- see build_mutation_marker_lines's
    docstring. Independent of *mark_ptm_sites*; both can be on at once.

    *dim_low_confidence*, if True, dims each residue's mutation-heatmap color
    in proportion to how low its pLDDT confidence is -- see
    build_confidence_dim_lines's docstring. Only affects the mutation and
    residue heatmaps; has no effect if neither is on.

    *mutation_low/mid/high_color* and *plddt_low/mid/high_color* customize
    the patient-count heatmaps' (mutation and residue) and the pLDDT heatmap's
    three-color scales (the middle color sits at the scale's midpoint). As
    long as all three still equal their MUTATION_DEFAULT_*/
    PLDDT_DEFAULT_* sentinels, that heatmap keeps using ChimeraX's real named
    "Reds"/"alphafold" palette exactly as before; the moment any of them
    differs, that heatmap switches to an explicit three-color gradient built
    from the current colors, in both the 3D coloring and its on-screen key,
    with the scale pinned to 0-max patients (mutation) or 0-100 (pLDDT) so
    the key's labels are exact.
    *ptm_marker_color*/*mutation_marker_color* similarly override the
    PTM-site sphere / mutation-position stick colors (default green/orange)
    -- any ChimeraX-valid color spec (name or "#RRGGBB" hex) works for all
    eight.

    *significance_heatmap*, if True, runs the per-residue hotspot permutation
    test (hotspot_significance.py, a port of Dr. Piccolo's R analysis: 9,999
    shuffles of the patient counts, BH FDR) and writes
    hotspot_significance.tsv plus a ChimeraX heatmap colored by -log10(FDR)
    (hotspot_significance.defattr / hotspot_significance_view.cxc).
    *significance_metric* "pvalue" colors it by the raw p-value instead
    (hotspot_significance_pvalue.defattr / hotspot_significance_pvalue_view.cxc).
    *extra_seed_cif_paths* are more structures of the same protein (e.g. other
    AlphaFold Server seeds): each is tested too, and every residue's p-values
    are combined across all structures with the harmonic mean p-value, as
    Dr. Piccolo's Aggregate_Results.R does (per-structure values go to
    hotspot_significance_by_structure.tsv). The heatmap is drawn on the main
    structure. Only the significance test uses the extra structures.

    Raises ValueError if neither uniprot nor gene is given, if a gene-only
    lookup can't be resolved to a UniProt accession, or if no AlphaFold
    structure, no CA atoms, or no gene symbol could be resolved. Raises
    FileNotFoundError if the selected mutation source's input file is missing.
    """
    uniprot = (uniprot or "").strip()
    gene = (gene or "").strip() or None
    custom_cif_path = Path(custom_cif_path) if custom_cif_path is not None else None

    if custom_cif_path is not None and not uniprot and not gene:
        if not custom_cif_path.exists():
            raise ValueError(f"Custom CIF file not found: {custom_cif_path}")
        detected = extract_uniprot_from_cif(custom_cif_path)
        if detected:
            uniprot = detected
            log_cb(f"Auto-detected UniProt ID from CIF metadata: {uniprot}")

    if not uniprot and not gene:
        raise ValueError(
            "Provide a UniProt accession, a gene symbol, or both."
            + (" Could not auto-detect one from the custom CIF file's metadata either."
               if custom_cif_path is not None else "")
        )

    if uniprot:
        uid = uniprot.upper()
    else:
        resolved_uid = _lookup_uniprot_from_gene(gene, log_cb)
        if resolved_uid is None:
            raise ValueError(
                f"Could not find a reviewed human UniProt accession for gene '{gene}'. "
                "Provide the UniProt accession directly."
            )
        uid = resolved_uid.upper()
        log_cb(f"Resolved {gene} -> {uid}")

    if ptm_source not in PTM_SOURCES:
        raise ValueError(f"Unknown PTM source '{ptm_source}' (expected one of {', '.join(PTM_SOURCES)})")
    if mutation_source not in MUTATION_SOURCES:
        raise ValueError(
            f"Unknown mutation source '{mutation_source}' (expected one of {', '.join(MUTATION_SOURCES)})"
        )
    if significance_metric not in SIGNIFICANCE_METRICS:
        raise ValueError(
            f"Unknown significance metric '{significance_metric}' "
            f"(expected one of {', '.join(SIGNIFICANCE_METRICS)})"
        )
    is_clinvar = mutation_source == "clinvar"
    mut_label = MUTATION_SOURCE_LABELS[mutation_source]
    unit = "submitters" if is_clinvar else "patients"
    source_file = _resolve_mutation_file(mutation_source, cosmic_file, clinvar_file)
    # Files that depend on the mutation source get a clinvar_ prefix; scripts that
    # also embed PhosphoSitePlus PTM markers get psp_ on top, so no combination
    # overwrites another's output in the protein's folder.
    mprefix = "clinvar_" if is_clinvar else ""
    prefix = mprefix + ("psp_" if mark_ptm_sites and ptm_source == "psp" else "")

    # ── 1. Locate CIF files (a caller-provided custom CIF, or download from
    #      AlphaFold DB if not already cached) ────────────────────────────────
    if custom_cif_path is not None:
        if not custom_cif_path.exists():
            raise ValueError(f"Custom CIF file not found: {custom_cif_path}")
        cif_files = [custom_cif_path]
        log_cb(f"Using custom CIF file: {custom_cif_path}")
    else:
        uniprot_dir = MODELS_ROOT / uid
        cif_files = find_canonical_cifs(uniprot_dir) if uniprot_dir.is_dir() else []

        if not cif_files:
            _download_cif(uid, log_cb)
            cif_files = find_canonical_cifs(uniprot_dir)

        if not cif_files:
            raise ValueError(f"No canonical AlphaFold CIF files found in {uniprot_dir}")

        log_cb(f"CIF fragment(s): {[f.name for f in cif_files]}")

    # ── 2. Extract CA coordinates from all fragments ──────────────────────────
    all_records: list[dict] = []
    for cf in cif_files:
        records = _load_ca_from_cif(cf)
        log_cb(f"  {cf.name}: {len(records)} CA atoms")
        all_records.extend(records)

    if not all_records:
        raise ValueError("No CA atoms could be extracted")

    all_ca_df = (
        pd.DataFrame(all_records, columns=["residue", "position", "x", "y", "z", "plddt"])
        .drop_duplicates(subset=["position"], keep="first")  # deduplicate overlapping fragments
        .sort_values("position")
        .reset_index(drop=True)
    )
    log_cb(f"Total unique CA atoms: {len(all_ca_df)}")

    # ── 3. Gene symbol ────────────────────────────────────────────────────────
    resolved_gene = gene or _lookup_gene(uid, log_cb)
    if resolved_gene is None:
        raise ValueError(
            f"Could not determine gene symbol for {uid}. Provide the gene symbol directly."
        )
    log_cb(f"Gene: {resolved_gene}")

    # ── 4. Missense mutations from the selected source ────────────────────────
    if not source_file.exists():
        raise FileNotFoundError(f"{mut_label} file not found: {source_file}")

    if is_clinvar:
        pos_mutations, pos_patients = _load_clinvar_mutations(
            resolved_gene, source_file, clinvar_classes, log_cb,
        )
    else:
        pos_mutations, pos_patients = _load_cosmic_mutations(resolved_gene, source_file, log_cb)
    log_cb(f"Missense mutation positions in {mut_label}: {len(pos_mutations)}")

    # ── 5. Patient counts within radius of each coordinate ────────────────────
    patients_within = _compute_patients_within_radius(all_ca_df, pos_patients)
    all_ca_df["patients_within_10A"] = all_ca_df["position"].map(patients_within).astype(int)

    # ── 6. Filter to mutation positions ───────────────────────────────────────
    mut_rows = []
    for _, row in all_ca_df.iterrows():
        pos = int(row["position"])
        if pos not in pos_mutations:
            continue
        mut_rows.append({
            "residue": row["residue"],
            "position": pos,
            "x": row["x"],
            "y": row["y"],
            "z": row["z"],
            "plddt": row["plddt"],
            "mutations": "; ".join(sorted(pos_mutations[pos])),
            "total_patients": pos_patients[pos],
            "patients_within_10A": patients_within.get(pos, 0),
        })

    mut_ca_df = pd.DataFrame(
        mut_rows,
        columns=["residue", "position", "x", "y", "z", "plddt", "mutations", "total_patients", "patients_within_10A"],
    )
    log_cb(f"CA atoms at mutation positions: {len(mut_ca_df)}")

    # ── 7. Write outputs ──────────────────────────────────────────────────────
    # Everything for this protein goes in its own {gene}_{uid} subfolder, so a
    # second export (or a different protein) never mixes files together, and the
    # folder is identifiable by gene name at a glance rather than only by
    # UniProt accession.
    safe_gene = re.sub(r"[^\w-]+", "_", resolved_gene).strip("_") or "unknown_gene"
    output_dir = Path(output_dir) / f"{safe_gene}_{uid}"
    output_dir.mkdir(parents=True, exist_ok=True)
    all_out = output_dir / f"{mprefix}all_ca.tsv"
    mut_out = output_dir / f"{mprefix}mutation_ca.tsv"

    all_ca_df.to_csv(all_out, sep="\t", index=False)
    mut_ca_df.to_csv(mut_out, sep="\t", index=False)

    log_cb("")
    log_cb("Done.")
    log_cb(f"  All CA coordinates : {all_out}  ({len(all_ca_df)} rows)")
    log_cb(f"  Mutation CA coords : {mut_out}  ({len(mut_ca_df)} rows)")

    # ── 8. ChimeraX heatmap/marker files (single-fragment proteins only) ──────
    mutation_defattr_out = mutation_chimerax_script_out = None
    residue_defattr_out = residue_chimerax_script_out = None
    plddt_chimerax_script_out = plain_chimerax_script_out = None
    significance_df = significance_out = significance_by_structure_out = None
    significance_defattr_out = significance_chimerax_script_out = None
    any_heatmap = mutation_heatmap or residue_heatmap or plddt_heatmap or significance_heatmap
    if not (any_heatmap or mark_ptm_sites or mark_mutations):
        log_cb("  No heatmaps or markers selected, skipping ChimeraX files.")
    elif len(cif_files) > 1:
        log_cb(
            f"  Skipping ChimeraX files{' and the hotspot significance test' if significance_heatmap else ''}: "
            f"{uid} spans {len(cif_files)} AlphaFold fragments, and only fragment 1's residues were exported above."
        )
    else:
        cif_path = cif_files[0].resolve()

        mutation_colors = (mutation_low_color, mutation_mid_color, mutation_high_color)
        plddt_colors = (plddt_low_color, plddt_mid_color, plddt_high_color)
        mutation_customized = mutation_colors != (
            MUTATION_DEFAULT_LOW_COLOR, MUTATION_DEFAULT_MID_COLOR, MUTATION_DEFAULT_HIGH_COLOR,
        )
        plddt_customized = plddt_colors != (
            PLDDT_DEFAULT_LOW_COLOR, PLDDT_DEFAULT_MID_COLOR, PLDDT_DEFAULT_HIGH_COLOR,
        )

        marker_lines: list[str] = []
        if mark_ptm_sites:
            ptm_positions = load_ptm_positions(uid, ptm_source, mutation_source, log_cb)
            if ptm_positions:
                ptm_marker_lines = build_ptm_marker_lines(all_ca_df, ptm_positions, color=ptm_marker_color)
                marker_lines += ptm_marker_lines
                log_cb(f"  Marking {len(ptm_marker_lines)} {_PTM_SOURCE_LABELS[ptm_source]} PTM site(s) "
                       f"as {ptm_marker_color} spheres")
            else:
                log_cb("  No PTM sites to mark.")

        if mark_mutations:
            if not mut_ca_df.empty:
                mutation_marker_lines = build_mutation_marker_lines(
                    mut_ca_df["position"].tolist(), color=mutation_marker_color,
                )
                marker_lines += mutation_marker_lines
                log_cb(f"  Marking {len(mut_ca_df)} mutation position(s) as {mutation_marker_color} sticks")
            else:
                log_cb(f"  No {mut_label} mutation positions found for {uid} — nothing to mark.")

        # The patient-count heatmaps: (attribute, per-residue data, file stem, key title, log label)
        patient_heatmaps = []
        if mutation_heatmap:
            patient_heatmaps.append(
                ("patients_within_10A", all_ca_df, "mutations", f"{unit.capitalize()} within 10 Å",
                 "mutation heatmap"),
            )
        if residue_heatmap:
            residue_df = all_ca_df[["position"]].copy()
            residue_df["patients_at_residue"] = (
                residue_df["position"].map(pos_patients).fillna(0).astype(int)
            )
            patient_heatmaps.append(
                ("patients_at_residue", residue_df, "mutations_at_residue", f"{unit.capitalize()} at residue",
                 "residue heatmap"),
            )

        for attr, source_df, stem, key_title, label in patient_heatmaps:
            defattr_out = output_dir / f"{mprefix}{stem}.defattr"
            script_out = output_dir / f"{prefix}{stem}_view.cxc"
            if attr == "patients_within_10A":
                mutation_defattr_out, mutation_chimerax_script_out = defattr_out, script_out
            else:
                residue_defattr_out, residue_chimerax_script_out = defattr_out, script_out

            # A separate copy (not all_ca_df itself) so the log-scaled column
            # never leaks into the returned ExportResult or the TSVs already
            # written above -- it exists only for this heatmap.
            heatmap_attr = attr
            heatmap_df = source_df
            if log_scale:
                heatmap_attr = f"{attr}_log"
                heatmap_df = source_df.copy()
                heatmap_df[heatmap_attr] = np.log1p(heatmap_df[attr])
                log_cb(f"  Log-scaling {label} (log1p of {attr})")

            dim_lines: list[str] = []
            if dim_low_confidence:
                chain = load_first_chain(cif_path)
                if chain is not None:
                    dim_lines = build_confidence_dim_lines(get_plddt_map(chain))
                    log_cb(f"  Dimming {len(dim_lines)} residue(s) by confidence on the {label}")

            heatmap_max = float(heatmap_df[heatmap_attr].max())
            mutation_palette = ":".join(mutation_colors) if mutation_customized else _MUTATION_KEY_PALETTE
            # A custom palette spreads its colors evenly over the range; pin
            # that range to 0-max so the middle color sits exactly at the
            # key's middle label, even for a protein with no 0-count residue
            mutation_range = (0.0, heatmap_max) if mutation_customized and heatmap_max > 0 else None
            key_lines = build_mutation_key_lines(
                heatmap_max, log_scale,
                low_color=mutation_low_color, mid_color=mutation_mid_color, high_color=mutation_high_color,
                title_base=key_title,
            )
            if mutation_customized:
                log_cb(f"  {label.capitalize()} colors: {mutation_low_color} (low) -> "
                       f"{mutation_mid_color} (middle) -> {mutation_high_color} (high)")

            write_defattr_file(heatmap_df, defattr_out, attr_name=heatmap_attr)
            write_chimerax_script(
                cif_path, defattr_out.resolve(), script_out,
                attr_name=heatmap_attr, palette=mutation_palette, value_range=mutation_range,
                extra_lines=dim_lines + marker_lines + key_lines,
                # "soft" lighting's depth cues come entirely from ambient
                # shadowing, which breaks once any part of the model is
                # transparent (see write_chimerax_script's docstring) --
                # only switch away from it when dim_lines actually added
                # per-residue transparency.
                lighting="simple" if dim_lines else "soft",
            )
            log_cb(f"  {label.capitalize()} attribute file : {defattr_out}")
            log_cb(f"  {label.capitalize()} script (open this in ChimeraX) : {script_out}")

        if significance_heatmap:
            seed_cifs = [cif_path] + [Path(p) for p in extra_seed_cif_paths]
            structures = [all_ca_df] + [
                _load_seed_structure(p, all_ca_df["position"].tolist()) for p in seed_cifs[1:]
            ]
            seeds = _seed_labels(seed_cifs)
            log_cb(f"  Hotspot significance: {len(structures)} structure(s), 9,999 shuffles each ...")
            summary, per_structure = run_significance(structures, pos_patients, seeds=seeds, log_cb=log_cb)

            significance_df = all_ca_df.merge(summary.drop(columns=["residue"]), on="position", how="left")
            significance_df.insert(
                significance_df.columns.get_loc("plddt") + 1, "mutations",
                significance_df["position"].map(lambda p: "; ".join(sorted(pos_mutations.get(int(p), ())))),
            )
            significance_df.insert(
                significance_df.columns.get_loc("mutations") + 1, "total_patients",
                significance_df["position"].map(pos_patients).fillna(0).astype(int),
            )
            significance_out = output_dir / f"{mprefix}hotspot_significance.tsv"
            significance_df.to_csv(significance_out, sep="\t", index=False)
            log_cb(f"  Hotspot significance table : {significance_out}")

            if len(per_structure) > 1:
                long = []
                for seed, ca, res in zip(seeds, structures, per_structure):
                    part = ca[["residue", "position", "x", "y", "z", "plddt"]].copy()
                    part.insert(0, "seed", seed)
                    for col in ("mutation_weight", "neighborhood_size", "hotspot_pvalue", "fdr", "is_hotspot"):
                        part[col] = res.table[col].to_numpy()
                    long.append(part)
                significance_by_structure_out = output_dir / f"{mprefix}hotspot_significance_by_structure.tsv"
                pd.concat(long, ignore_index=True).to_csv(significance_by_structure_out, sep="\t", index=False)
                log_cb(f"  Per-structure significance table : {significance_by_structure_out}")

            sig_col, sig_attr, sig_suffix, _title = _SIG_METRIC_INFO[significance_metric]
            values = significance_df[sig_col]
            if values.notna().any():
                sig_df = significance_df.loc[values.notna(), ["position"]].copy()
                # + 0.0 turns the -0.0 of a value of 1 into a plain 0
                sig_df[sig_attr] = (-np.log10(values[values.notna()].clip(lower=1e-300))).round(4) + 0.0
                significance_defattr_out = output_dir / f"{mprefix}hotspot_significance{sig_suffix}.defattr"
                significance_chimerax_script_out = output_dir / f"{prefix}hotspot_significance{sig_suffix}_view.cxc"
                write_defattr_file(sig_df, significance_defattr_out, attr_name=sig_attr)
                write_chimerax_script(
                    cif_path, significance_defattr_out.resolve(), significance_chimerax_script_out,
                    attr_name=sig_attr, palette=significance_palette(),
                    extra_lines=marker_lines + build_significance_key_lines(significance_metric),
                )
                log_cb(f"  Significance heatmap attribute file : {significance_defattr_out}")
                log_cb(f"  Significance heatmap script (open this in ChimeraX) : {significance_chimerax_script_out}")
            else:
                log_cb("  No significance heatmap written: the test was skipped for every structure.")

        if plddt_heatmap:
            plddt_chimerax_script_out = output_dir / f"{prefix}plddt_view.cxc"
            plddt_palette = ":".join(plddt_colors) if plddt_customized else _PLDDT_KEY_PALETTE
            if plddt_customized:
                log_cb(f"  pLDDT heatmap colors: {plddt_low_color} (low) -> "
                       f"{plddt_mid_color} (middle) -> {plddt_high_color} (high)")
            write_plddt_chimerax_script(
                cif_path, plddt_chimerax_script_out, palette=plddt_palette,
                value_range=(0, 100) if plddt_customized else None,
                extra_lines=marker_lines + build_plddt_key_lines(*plddt_colors),
            )
            log_cb(f"  pLDDT heatmap script (open this in ChimeraX) : {plddt_chimerax_script_out}")

        if (mark_ptm_sites or mark_mutations) and not any_heatmap:
            plain_chimerax_script_out = output_dir / f"{prefix}markers_view.cxc"
            write_plain_chimerax_script(cif_path, plain_chimerax_script_out, extra_lines=marker_lines)
            log_cb(f"  Marker script (open this in ChimeraX) : {plain_chimerax_script_out}")

    return ExportResult(
        uid=uid, gene=resolved_gene,
        all_ca_df=all_ca_df, mut_ca_df=mut_ca_df,
        all_out=all_out, mut_out=mut_out,
        mutation_defattr_out=mutation_defattr_out,
        mutation_chimerax_script_out=mutation_chimerax_script_out,
        plddt_chimerax_script_out=plddt_chimerax_script_out,
        plain_chimerax_script_out=plain_chimerax_script_out,
        residue_defattr_out=residue_defattr_out,
        residue_chimerax_script_out=residue_chimerax_script_out,
        significance_df=significance_df,
        significance_out=significance_out,
        significance_by_structure_out=significance_by_structure_out,
        significance_defattr_out=significance_defattr_out,
        significance_chimerax_script_out=significance_chimerax_script_out,
    )


@dataclass
class BatchExportItem:
    """One protein's outcome within a run_batch_export() batch."""
    token: str
    result: ExportResult | None = None
    error: str | None = None


def run_batch_export(
    tokens: list[str],
    cosmic_file: Path | None = None,
    output_dir: Path = OUTPUT_DIR,
    mutation_heatmap: bool = True,
    plddt_heatmap: bool = False,
    mark_ptm_sites: bool = False,
    mark_mutations: bool = False,
    log_scale: bool = False,
    dim_low_confidence: bool = False,
    mutation_low_color: str = MUTATION_DEFAULT_LOW_COLOR,
    mutation_mid_color: str = MUTATION_DEFAULT_MID_COLOR,
    mutation_high_color: str = MUTATION_DEFAULT_HIGH_COLOR,
    plddt_low_color: str = PLDDT_DEFAULT_LOW_COLOR,
    plddt_mid_color: str = PLDDT_DEFAULT_MID_COLOR,
    plddt_high_color: str = PLDDT_DEFAULT_HIGH_COLOR,
    ptm_marker_color: str = PTM_MARKER_DEFAULT_COLOR,
    mutation_marker_color: str = MUTATION_MARKER_DEFAULT_COLOR,
    residue_heatmap: bool = False,
    ptm_source: str = DEFAULT_PTM_SOURCE,
    mutation_source: str = DEFAULT_MUTATION_SOURCE,
    clinvar_file: Path | None = None,
    clinvar_classes=DEFAULT_CLINVAR_CLASSES,
    significance_heatmap: bool = False,
    significance_metric: str = "fdr",
    progress_cb: Callable[[int, int, str], None] | None = None,
    log_cb: Callable[[str], None] = print,
) -> list[BatchExportItem]:
    """Run run_export() once per entry in *tokens* (each a gene symbol or a
    UniProt accession, auto-detected via looks_like_uniprot_id), applying the
    same heatmap/marker options to every protein.

    Each protein's own outputs land in their own Output/3D Modeling/{gene}_{uid}/
    subfolder (run_export's own design), so a batch never mixes proteins'
    files together. A failure on one protein (bad token, no AlphaFold model,
    no gene symbol resolvable, etc.) is logged and skipped rather than
    aborting the rest of the batch -- check each BatchExportItem.error to see
    which, if any, failed.

    *progress_cb*, if given, is called as progress_cb(index, total, token)
    (1-based index) right before each protein starts, for a caller that wants
    to show "N/total" progress independent of the log stream.

    The selected mutation source (COSMIC or ClinVar) is read once and cached
    across the whole batch (see _load_cosmic_dataframe and
    _load_clinvar_mutations) -- without that, scanning it fresh per protein
    would make a large batch prohibitively slow.
    """
    if mutation_source in MUTATION_SOURCES:  # an unknown one is reported by run_export itself
        source_file = _resolve_mutation_file(mutation_source, cosmic_file, clinvar_file)
        if mutation_source == "clinvar":
            clinvar_file = source_file
        else:
            cosmic_file = source_file

    total = len(tokens)
    items: list[BatchExportItem] = []
    for i, raw_token in enumerate(tokens, 1):
        token = raw_token.strip()
        if progress_cb is not None:
            progress_cb(i, total, token)
        log_cb("")
        log_cb(f"── [{i}/{total}] {token} " + "─" * max(0, 40 - len(token)))

        kwargs = dict(
            cosmic_file=cosmic_file, output_dir=output_dir,
            ptm_source=ptm_source, mutation_source=mutation_source,
            clinvar_file=clinvar_file, clinvar_classes=clinvar_classes,
            mutation_heatmap=mutation_heatmap, residue_heatmap=residue_heatmap,
            plddt_heatmap=plddt_heatmap, significance_heatmap=significance_heatmap,
            significance_metric=significance_metric,
            mark_ptm_sites=mark_ptm_sites, mark_mutations=mark_mutations,
            log_scale=log_scale, dim_low_confidence=dim_low_confidence,
            mutation_low_color=mutation_low_color, mutation_mid_color=mutation_mid_color,
            mutation_high_color=mutation_high_color,
            plddt_low_color=plddt_low_color, plddt_mid_color=plddt_mid_color,
            plddt_high_color=plddt_high_color,
            ptm_marker_color=ptm_marker_color, mutation_marker_color=mutation_marker_color,
            log_cb=log_cb,
        )
        try:
            if looks_like_uniprot_id(token):
                result = run_export(uniprot=token, **kwargs)
            else:
                result = run_export(gene=token, **kwargs)
        except (FileNotFoundError, ValueError, RuntimeError) as exc:
            log_cb(f"  Error: {exc}")
            items.append(BatchExportItem(token=token, error=str(exc)))
        else:
            items.append(BatchExportItem(token=token, result=result))

    n_ok = sum(1 for item in items if item.result is not None)
    log_cb("")
    log_cb(f"Batch complete: {n_ok}/{total} succeeded.")
    return items


def main() -> None:
    """Export all alpha-carbon coordinates and mutation-site coordinates for a given UniProt protein."""
    parser = argparse.ArgumentParser(
        description=(
            "Export alpha-carbon coordinates for all residues and COSMIC missense-mutation sites."
        )
    )
    parser.add_argument(
        "proteins", nargs="*", default=[],
        help="One or more gene symbols and/or UniProt accessions (e.g. "
             "TP53 P04637 EGFR), auto-detected and each exported in turn. "
             "A UniProt accession's gene symbol, or a gene symbol's UniProt "
             "accession, is resolved automatically as needed.",
    )
    parser.add_argument(
        "--gene",
        help="Deprecated alias for a single positional token -- kept for "
             "backward compatibility. Added to the proteins list above if given.",
    )
    parser.add_argument(
        "--cosmic",
        default=None,
        help="Path to COSMIC Mutant Census TSV (default: auto-detected from data/input/cosmic/)",
    )
    parser.add_argument(
        "--mutation-source", choices=MUTATION_SOURCES, default=DEFAULT_MUTATION_SOURCE,
        help="Where mutation counts come from: 'cosmic' (default, distinct patients) "
             "or 'clinvar' (ClinVar submitters). ClinVar outputs get a clinvar_ file prefix.",
    )
    parser.add_argument(
        "--ptm-source", choices=PTM_SOURCES, default=DEFAULT_PTM_SOURCE,
        help="Which Step-1 PTM data --mark-ptm-sites uses: 'ptmd' (default) or "
             "'psp' (PhosphoSitePlus). Run the pipeline's Step 1 with that source first.",
    )
    parser.add_argument(
        "--clinvar", default=None,
        help="Path to ClinVar variant_summary.txt(.gz) for --mutation-source clinvar "
             "(default: auto-detected from data/input/ClinVar/)",
    )
    parser.add_argument(
        "--clinvar-classes", nargs="+", default=list(DEFAULT_CLINVAR_CLASSES),
        help="ClinVar classification classes that count with --mutation-source clinvar "
             "(keys such as P LP VUS LB B CONFLICTING; default: P LP).",
    )
    parser.add_argument(
        "--custom-cif",
        default=None,
        help="Use this specific CIF file instead of the AlphaFold DB model -- "
             "e.g. a seeded AlphaFold Server prediction you generated yourself "
             "via the CIF Variance tool's 'Generate AlphaFold Seeds JSON' "
             "option. Nothing is downloaded or written to cif_models/ in this "
             "case. Requires zero or one protein token above: with one, it's "
             "used as the UniProt/gene for COSMIC lookup; with none, the "
             "UniProt ID is auto-detected from the CIF file's own metadata.",
    )
    parser.add_argument(
        "--mutation-heatmap", action=argparse.BooleanOptionalAction, default=True,
        help="Generate the mutation (patients-within-10A) ChimeraX heatmap. "
             "Enabled by default; use --no-mutation-heatmap to skip it.",
    )
    parser.add_argument(
        "--residue-heatmap", action="store_true",
        help="Also generate a ChimeraX heatmap script colored by the number of "
             "patients with a mutation at each residue itself (rather than "
             "within 10 A of it). Written to its own mutations_at_residue "
             "files, so it can be used with or without --mutation-heatmap.",
    )
    parser.add_argument(
        "--plddt-heatmap", action="store_true",
        help="Also generate a ChimeraX heatmap script colored by AlphaFold's "
             "per-residue pLDDT confidence, using ChimeraX's built-in "
             "AlphaFold palette.",
    )
    parser.add_argument(
        "--significance-heatmap", action="store_true",
        help="Run the per-residue hotspot permutation test (9,999 shuffles, BH FDR) "
             "and write hotspot_significance.tsv plus a ChimeraX heatmap colored by "
             "its FDR (or p-value, with --significance-metric pvalue).",
    )
    parser.add_argument(
        "--significance-metric", choices=SIGNIFICANCE_METRICS, default="fdr",
        help="What the significance heatmap colors by: 'fdr' (default, corrected for "
             "testing every residue) or 'pvalue' (raw, uncorrected).",
    )
    parser.add_argument(
        "--extra-seed-cif", nargs="+", default=[],
        help="With --custom-cif and --significance-heatmap: more structures of the "
             "same protein (e.g. other AlphaFold Server seeds). Each is tested and "
             "the p-values are combined across all structures.",
    )
    parser.add_argument(
        "--log-scale", action="store_true",
        help="Color the mutation and residue heatmaps by log1p of their patient "
             "count instead of the raw count -- helps when patient counts are "
             "heavily right-skewed and a linear scale would crush most "
             "residues into one flat color. Has no effect on the pLDDT heatmap.",
    )
    parser.add_argument(
        "--mark-ptm-sites", action="store_true",
        help="Mark each known PTM site with a small green sphere at its CA "
             "coordinate, layered on top of whichever heatmap(s) are "
             "generated (or a plain cartoon if neither is).",
    )
    parser.add_argument(
        "--mark-mutations", action="store_true",
        help="Show each COSMIC mutation position's side chain as an orange "
             "stick, layered on top of whichever heatmap(s) are generated "
             "(or a plain cartoon if neither is). Independent of "
             "--mark-ptm-sites; both can be used together.",
    )
    parser.add_argument(
        "--dim-low-confidence", action="store_true",
        help="Dim each residue's mutation/residue-heatmap color in proportion to "
             "how low its pLDDT confidence is (100 - pLDDT percent transparent). "
             "Only affects those two heatmaps, and switches their lighting "
             "from 'soft' to 'simple' (ChimeraX's ambient shadows don't "
             "render correctly with transparent geometry present).",
    )
    parser.add_argument(
        "--mutation-low-color", default=MUTATION_DEFAULT_LOW_COLOR,
        help=f"Color (ChimeraX name or #RRGGBB hex) for the mutation heatmap's "
             f"low end (default: {MUTATION_DEFAULT_LOW_COLOR}, i.e. the built-in "
             f"'Reds' palette). Changing any of the three mutation colors "
             f"switches from 'Reds' to a custom low -> middle -> high "
             f"gradient; any left unchanged keep their default.",
    )
    parser.add_argument(
        "--mutation-mid-color", default=MUTATION_DEFAULT_MID_COLOR,
        help=f"Color for the middle of the mutation heatmap's scale (half the "
             f"max) (default: {MUTATION_DEFAULT_MID_COLOR}). See --mutation-low-color.",
    )
    parser.add_argument(
        "--mutation-high-color", default=MUTATION_DEFAULT_HIGH_COLOR,
        help=f"Color for the mutation heatmap's high end (default: "
             f"{MUTATION_DEFAULT_HIGH_COLOR}). See --mutation-low-color.",
    )
    parser.add_argument(
        "--plddt-low-color", default=PLDDT_DEFAULT_LOW_COLOR,
        help=f"Color for the pLDDT heatmap's low-confidence end (default: "
             f"{PLDDT_DEFAULT_LOW_COLOR}, i.e. the built-in 'alphafold' "
             f"palette). See --mutation-low-color for how the three colors combine.",
    )
    parser.add_argument(
        "--plddt-mid-color", default=PLDDT_DEFAULT_MID_COLOR,
        help=f"Color for pLDDT 50, the middle of the pLDDT heatmap's scale "
             f"(default: {PLDDT_DEFAULT_MID_COLOR}).",
    )
    parser.add_argument(
        "--plddt-high-color", default=PLDDT_DEFAULT_HIGH_COLOR,
        help=f"Color for the pLDDT heatmap's high-confidence end (default: "
             f"{PLDDT_DEFAULT_HIGH_COLOR}).",
    )
    parser.add_argument(
        "--ptm-marker-color", default=PTM_MARKER_DEFAULT_COLOR,
        help=f"Color for --mark-ptm-sites spheres (default: {PTM_MARKER_DEFAULT_COLOR}).",
    )
    parser.add_argument(
        "--mutation-marker-color", default=MUTATION_MARKER_DEFAULT_COLOR,
        help=f"Color for --mark-mutations sticks (default: {MUTATION_MARKER_DEFAULT_COLOR}).",
    )
    args = parser.parse_args()

    tokens = list(args.proteins)
    if args.gene:
        tokens.append(args.gene)

    if args.custom_cif:
        if len(tokens) > 1:
            sys.exit("Error: --custom-cif can only be used with zero or one protein token.")
        token = tokens[0].strip() if tokens else ""
        kwargs = dict(
            cosmic_file=Path(args.cosmic) if args.cosmic else None,
            custom_cif_path=Path(args.custom_cif),
            extra_seed_cif_paths=[Path(p) for p in args.extra_seed_cif],
            mutation_heatmap=args.mutation_heatmap,
            residue_heatmap=args.residue_heatmap,
            plddt_heatmap=args.plddt_heatmap,
            significance_heatmap=args.significance_heatmap,
            significance_metric=args.significance_metric,
            mark_ptm_sites=args.mark_ptm_sites,
            mark_mutations=args.mark_mutations,
            log_scale=args.log_scale,
            dim_low_confidence=args.dim_low_confidence,
            mutation_low_color=args.mutation_low_color,
            mutation_mid_color=args.mutation_mid_color,
            mutation_high_color=args.mutation_high_color,
            plddt_low_color=args.plddt_low_color,
            plddt_mid_color=args.plddt_mid_color,
            plddt_high_color=args.plddt_high_color,
            ptm_marker_color=args.ptm_marker_color,
            mutation_marker_color=args.mutation_marker_color,
            ptm_source=args.ptm_source, mutation_source=args.mutation_source,
            clinvar_file=Path(args.clinvar) if args.clinvar else None,
            clinvar_classes=args.clinvar_classes,
            log_cb=print,
        )
        try:
            if not token:
                run_export(**kwargs)
            elif looks_like_uniprot_id(token):
                run_export(uniprot=token, **kwargs)
            else:
                run_export(gene=token, **kwargs)
        except (FileNotFoundError, ValueError, RuntimeError) as exc:
            sys.exit(f"Error: {exc}")
        return

    if not tokens:
        sys.exit("Error: Provide at least one gene symbol or UniProt accession.")
    if args.extra_seed_cif:
        sys.exit("Error: --extra-seed-cif needs --custom-cif (the main structure).")

    try:
        items = run_batch_export(
            tokens,
            cosmic_file=Path(args.cosmic) if args.cosmic else None,
            mutation_heatmap=args.mutation_heatmap,
            residue_heatmap=args.residue_heatmap,
            plddt_heatmap=args.plddt_heatmap,
            significance_heatmap=args.significance_heatmap,
            significance_metric=args.significance_metric,
            mark_ptm_sites=args.mark_ptm_sites,
            mark_mutations=args.mark_mutations,
            log_scale=args.log_scale,
            dim_low_confidence=args.dim_low_confidence,
            mutation_low_color=args.mutation_low_color,
            mutation_mid_color=args.mutation_mid_color,
            mutation_high_color=args.mutation_high_color,
            plddt_low_color=args.plddt_low_color,
            plddt_mid_color=args.plddt_mid_color,
            plddt_high_color=args.plddt_high_color,
            ptm_marker_color=args.ptm_marker_color,
            mutation_marker_color=args.mutation_marker_color,
            ptm_source=args.ptm_source, mutation_source=args.mutation_source,
            clinvar_file=Path(args.clinvar) if args.clinvar else None,
            clinvar_classes=args.clinvar_classes,
        )
    except (FileNotFoundError, ValueError, RuntimeError) as exc:
        sys.exit(f"Error: {exc}")

    if not any(item.result is not None for item in items):
        sys.exit(1)


if __name__ == "__main__":
    main()
