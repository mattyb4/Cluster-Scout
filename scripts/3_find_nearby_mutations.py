"""Pipeline Step 3: compute 3D distances between hotspots and mutations using
the downloaded AlphaFold structures.

--mode ptm-proximity (default) finds, for each PTM site, every COSMIC hotspot
mutation on that protein whose alpha-carbon is within DISTANCE_CUTOFF
Angstroms, splitting results into "within 5 sequence positions" (likely
directly disrupting) vs. "more than 5" (spatially close but sequence-distant)
of the PTM site. Writes Output/ptm_mutation_proximity_db.tsv (one row per PTM
site) and Output/ptm_mutation_proximity_long.tsv (one row per PTM/mutation
pair); Step 4 fills in the annotation columns both files leave blank here.
With --ptm-source psp, the PTM sites come from PhosphoSitePlus instead
(Step 1's PSP_COSMIC_hotspots_by_protein.tsv), and the outputs get a "psp_"
prefix plus columns for each site's LTP/HTP/CST evidence counts and disease
associations.

--mode mutation-clustering instead finds, for each hotspot mutation, every
OTHER hotspot mutation on that protein within the same cutoff -- symmetric,
so a nearby pair (A, B) produces one row anchored on A and one anchored on B,
with the same within-5 / more-than-5 sequence-position split as above.
Writes Output/mutation_cluster_db.tsv and Output/mutation_cluster_long.tsv.

In both modes each protein also gets a per-residue hotspot permutation
test (hotspot_significance.py): every missense mutation's patient count
(Step 1's missense_position_counts) is shuffled across the structure 9,999
times, giving each residue a p-value for having more patients within 10 A than
chance, BH-adjusted across the protein. The PTM site's values go in
ptm_hotspot_pvalue / ptm_hotspot_fdr (both files); each nearby mutation's own
in mutation_hotspot_pvalue / mutation_hotspot_fdr (long file). In
mutation-clustering mode the anchor mutation's residue goes in
anchor_hotspot_pvalue / anchor_hotspot_fdr (both files) and each nearby
mutation's in mutation_hotspot_pvalue / mutation_hotspot_fdr (long file). Blank when the
test couldn't run (fewer than 2 mutation hits, or a Step-1 file from before
this column existed).

Positions the structure has no residue for, or that could only be reached via
a residue/PTM mismatch, are logged (not silently dropped) to
Output/logs/ptm_skipped.tsv or mutation_cluster_skipped.tsv.
"""
import argparse
import csv
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from tqdm import tqdm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hotspot_significance import PermutationSource, score_structure  # noqa: E402
from pipeline_utils import (  # noqa: E402
    AA3TO1,
    DEFAULT_MUTATION_SOURCE,
    DEFAULT_PTM_SOURCE,
    MUT_RE,
    MUTATION_SOURCES,
    PTM_SOURCES,
    SITE_RE,
    cluster_output_paths,
    find_canonical_cif,
    get_plddt_map,
    hotspots_tsv_path,
    load_first_chain,
    load_pae_matrix,
    project_root,
    ptm_output_paths,
)

PROJECT_ROOT = project_root(__file__)
MODELS_ROOT = PROJECT_ROOT / "cif_models"
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "Output"
# Set from args.mode at the top of main() -- ptm-proximity's default here only
# matters for tests/direct calls that skip main() and monkeypatch this directly.
PTM_TSV_PATH = hotspots_tsv_path(PROJECT_ROOT, "ptm-proximity")

_PTM_ROWS: list[dict[str, Any]] | None = None

DISTANCE_CUTOFF = 10.0  # Angstroms, adjust as needed

# Extra wide-format columns for --ptm-source psp. Columns that mean the same
# thing in both sources (ptm_diseases: cancer-related diseases) keep their
# shared name; these have no PTMD equivalent.
PSP_WIDE_COLUMNS = [
    "psp_ltp",             # low-throughput literature records (PSP LT_LIT)
    "psp_htp",             # high-throughput mass-spec papers (PSP MS_LIT)
    "psp_cst",             # Cell Signaling Technology's own MS runs (PSP MS_CST)
    "disease_associated",  # yes/no: any disease association in PSP
    "psp_diseases",        # every associated disease, with PSP's alteration
]

def get_ptm_rows():
    """Lazy-load and cache PTM rows from the intermediate TSV to avoid repeated file I/O."""
    global _PTM_ROWS
    if _PTM_ROWS is None:
        with PTM_TSV_PATH.open("r", encoding="utf-8", newline="") as handle:
            _PTM_ROWS = list(csv.DictReader(handle, delimiter="\t"))
    return _PTM_ROWS

def get_ca_coord_map(chain):
    """Map each residue number to its alpha-carbon coordinate (the first CA atom
    if a residue has more than one). Built once per structure -- scanning every
    atom per residue lookup made clustering cost scale with pairs x atoms."""
    mask = chain.atom_name == "CA"
    coord_map = {}
    for res_id, coord in zip(chain.res_id[mask].tolist(), chain.coord[mask]):
        coord_map.setdefault(res_id, coord)
    return coord_map

def get_residue_aa_map(chain):
    """Map each residue number to its one-letter amino acid ("?" if unrecognized).
    Reads the per-atom arrays directly -- iterating the chain atom by atom builds
    a Python Atom object per atom, which dominated runtime on large structures."""
    aa_map: dict[int, str] = {}
    for res_id, res_name in zip(chain.res_id.tolist(), chain.res_name.tolist()):
        if res_id not in aa_map:
            aa_map[res_id] = AA3TO1.get(res_name, "?")
    return aa_map

def compute_distance(coord1, coord2):
    """Compute the Euclidean distance between two 3D coordinate arrays."""
    return np.linalg.norm(coord1 - coord2)

def find_nearby_mutations(chain, ptm_pos, mutation_entries, pae_matrix=None, cutoff=DISTANCE_CUTOFF, max_pae=None,
                          ca_coords=None):
    """Find mutations within a distance cutoff of a PTM site, with optional PAE filtering.

    ca_coords is get_ca_coord_map(chain), built here if not passed -- callers
    scanning many PTM sites on one structure should build it once and pass it in.
    """
    if ca_coords is None:
        ca_coords = get_ca_coord_map(chain)
    results = []

    ptm_coord = ca_coords.get(ptm_pos)

    if ptm_coord is None:
        return results

    for mutation, mut_pos in mutation_entries:
        mut_coord = ca_coords.get(mut_pos)

        if mut_coord is None:
            continue

        distance = compute_distance(ptm_coord, mut_coord)

        if distance <= cutoff:
            pae = None
            if pae_matrix is not None:
                i, j = ptm_pos - 1, mut_pos - 1
                if 0 <= i < pae_matrix.shape[0] and 0 <= j < pae_matrix.shape[1]:
                    pae = (pae_matrix[i, j] + pae_matrix[j, i]) / 2
            if max_pae is not None and pae is not None and pae > max_pae:
                continue
            results.append({
                "mutation": mutation,
                "mutation_pos": mut_pos,
                "distance": distance,
                "pae": pae,
            })

    return results


def find_mutation_clusters(chain, mutation_entries, pae_matrix=None, cutoff=DISTANCE_CUTOFF, max_pae=None,
                           ca_coords=None):
    """For each mutation, find other mutations within cutoff Angstroms in 3D space."""
    if ca_coords is None:
        ca_coords = get_ca_coord_map(chain)
    # Mutations at positions with no CA atom have no coordinate -- they can be
    # neither an anchor nor a neighbor.
    mut_list = [(mut, pos) for mut, pos in mutation_entries if pos in ca_coords]
    results = {}
    if not mut_list:
        return results
    coords = np.array([ca_coords[pos] for _, pos in mut_list])

    for i, (anchor_mut, anchor_pos) in enumerate(mut_list):
        # One vectorized pass per anchor rather than an n x n matrix, which would
        # need gigabytes for proteins with thousands of mutations.
        distances = np.linalg.norm(coords - coords[i], axis=1)
        nearby = []
        for j in np.flatnonzero(distances <= cutoff):
            if i == j:
                continue
            other_mut, other_pos = mut_list[j]
            pae = None
            if pae_matrix is not None:
                ii, jj = anchor_pos - 1, other_pos - 1
                if 0 <= ii < pae_matrix.shape[0] and 0 <= jj < pae_matrix.shape[1]:
                    pae = (pae_matrix[ii, jj] + pae_matrix[jj, ii]) / 2
            if max_pae is not None and pae is not None and pae > max_pae:
                continue
            nearby.append({
                "mutation": other_mut,
                "mutation_pos": other_pos,
                "distance": distances[j],
                "pae": pae,
            })

        if nearby:
            results[(anchor_mut, anchor_pos)] = nearby

    return results


PTM_RE = re.compile(r"([A-Z])(\d+)")  # e.g., S557


def parse_ptm_entries(uniprot):
    """Extract deduplicated PTM site positions and modification types for a UniProt ID from the input TSV."""
    entries = {}  # (ptm_site, position) -> ptm_type, deduplicates by site+type

    for row in get_ptm_rows():
        if row.get("uniprot_id") != uniprot:
            continue
        field = row.get("ptms_on_protein", "")
        for token in re.split(r";", field):
            token = token.strip()
            if ":" in token:
                site_part, ptm_type = token.split(":", 1)
                ptm_type = ptm_type.strip()
            else:
                site_part = token
                ptm_type = ""
            match = PTM_RE.search(site_part.strip())
            if match:
                ptm_site = f"{match.group(1)}{match.group(2)}"
                position = int(match.group(2))
                entries[(ptm_site, position)] = ptm_type

    return sorted([(site, pos, mod) for (site, pos), mod in entries.items()], key=lambda x: x[1])


def parse_gene_name(uniprot):
    """Look up the gene symbol for a UniProt ID in the input TSV."""
    for row in get_ptm_rows():
        if row.get("uniprot_id") == uniprot:
            return row.get("gene", "")

    return ""


def parse_isoform_safe_length(uniprot):
    """Return the position past which COSMIC's mutation numbering for this protein
    no longer matches the canonical AlphaFold-modeled sequence, or None if COSMIC's
    numbering matches canonical throughout.

    Only step-1 files from before canonical renumbering (cosmic_numbering.py)
    carry this column; current ones list unmapped_mutations instead."""
    for row in get_ptm_rows():
        if row.get("uniprot_id") == uniprot:
            value = row.get("isoform_safe_length", "")
            if value and value.strip():
                return int(float(value))
            return None

    return None

def parse_unmapped_mutations(uniprot):
    """Mutation labels Step 1 couldn't place on the canonical sequence (kept in
    COSMIC's numbering) -- these get the (isoform?) tag."""
    for row in get_ptm_rows():
        if row.get("uniprot_id") == uniprot:
            return {m.strip() for m in (row.get("unmapped_mutations", "") or "").split(";") if m.strip()}
    return set()


def parse_cosmic_labels(uniprot):
    """Map output mutation label -> COSMIC's own label, for mutations Step 1
    moved into canonical numbering (e.g. 'R249Q' -> 'R248Q')."""
    labels = {}
    for row in get_ptm_rows():
        if row.get("uniprot_id") != uniprot:
            continue
        for entry in (row.get("cosmic_mutation_labels", "") or "").split(";"):
            new, sep, old = entry.strip().partition("=")
            if sep:
                labels[new] = old
    return labels


def cosmic_label(mutation, cosmic_labels):
    """COSMIC's label for an output mutation label (ignoring any (isoform?) tag)."""
    clean = mutation.replace("(isoform?)", "")
    return cosmic_labels.get(clean, clean)


def tag_uncertain_mutations(uniprot, mutation_entries, pos_to_aa):
    """Tag (don't drop) mutations whose position isn't reliably on this
    structure: the structure's residue isn't the reference residue, Step 1
    couldn't place it on the canonical sequence, or (older step-1 files) it's
    past isoform_safe_length even if it matches by coincidence."""
    safe_length = parse_isoform_safe_length(uniprot)
    unmapped = parse_unmapped_mutations(uniprot)
    return [
        (mut + "(isoform?)", pos) if (
            pos not in pos_to_aa
            or pos_to_aa[pos] != mut[0]
            or mut in unmapped
            or (safe_length is not None and pos > safe_length)
        )
        else (mut, pos)
        for mut, pos in mutation_entries
    ]


MUT_COUNT_RE = re.compile(r"\((\d+)\)")  # e.g., (5) in "R482H (5)"

def parse_mutation_positions(uniprot=None):
    """Extract all mutation positions and labels for a protein from the input TSV."""
    mutation_entries = set()

    for row in get_ptm_rows():
        if uniprot and row.get("uniprot_id") != uniprot:
            continue

        fields = [row.get("mutations_on_protein", "")]
        for field in fields:
            for token in re.split(r"[;,]", field):
                match = MUT_RE.search(token.strip())
                if match:
                    mutation = f"{match.group(1)}{match.group(2)}{match.group(3)}"
                    mutation_entries.add((mutation, int(match.group(2))))

    return sorted(mutation_entries, key=lambda x: (x[1], x[0]))


def parse_mutation_patient_counts(uniprot):
    """Map each (mutation, position) for this protein to its COSMIC affected-case
    (patient) count, as recorded in mutations_on_protein, e.g. "R482H (5)" -> 5."""
    counts: dict[tuple[str, int], int] = {}

    for row in get_ptm_rows():
        if row.get("uniprot_id") != uniprot:
            continue

        for token in re.split(r"[;,]", row.get("mutations_on_protein", "")):
            token = token.strip()
            mut_match = MUT_RE.search(token)
            count_match = MUT_COUNT_RE.search(token)
            if mut_match and count_match:
                mutation = f"{mut_match.group(1)}{mut_match.group(2)}{mut_match.group(3)}"
                counts[(mutation, int(mut_match.group(2)))] = int(count_match.group(1))

    return counts


def parse_missense_position_counts(uniprot):
    """Patients per canonical position over every missense mutation of this
    protein (Step 1's missense_position_counts, '249:5; ...'), or None if the
    Step-1 file predates that column."""
    for row in get_ptm_rows():
        if row.get("uniprot_id") != uniprot:
            continue
        if "missense_position_counts" not in row:
            return None
        counts: dict[int, int] = {}
        for entry in (row.get("missense_position_counts", "") or "").split(";"):
            pos, sep, n = entry.strip().partition(":")
            if sep and pos.isdigit() and n.isdigit():
                counts[int(pos)] = counts.get(int(pos), 0) + int(n)
        return counts
    return None


def hotspot_significance(ca_coords, pos_to_aa, weights):
    """Per-residue hotspot permutation test on one structure: position ->
    (p-value, FDR). Empty when *weights* is None or the test can't run.

    Each call draws its own shuffles (fixed seed, so reruns match) rather than
    sharing a cache across proteins, which would hold n x 9,999 indices for
    every protein length at once."""
    if weights is None or not ca_coords:
        return {}
    positions = sorted(ca_coords)
    coords = np.array([ca_coords[p] for p in positions], dtype=np.float64)
    ca_df = pd.DataFrame({
        "position": positions,
        "residue": [pos_to_aa.get(p, "?") for p in positions],
        "x": coords[:, 0], "y": coords[:, 1], "z": coords[:, 2],
    })
    result = score_structure(ca_df, weights, permutations=PermutationSource())
    if result.skipped:
        return {}
    table = result.table
    return {int(p): (float(pv), float(f))
            for p, pv, f in zip(table["position"], table["hotspot_pvalue"], table["fdr"])}


def format_significance(value):
    """A p-value/FDR for the output files: 4 significant digits, blank if missing."""
    return "" if value is None or np.isnan(value) else f"{value:.4g}"


def significance_values(significance, pos):
    """[p-value, FDR] for *pos* from a hotspot_significance() result, formatted
    for the output files (blank when the residue has no value)."""
    p_val, fdr = significance.get(pos, (None, None))
    return [format_significance(p_val), format_significance(fdr)]


def warn_missing_missense_counts():
    """Print a note when the Step-1 file predates missense_position_counts."""
    if get_ptm_rows() and "missense_position_counts" not in get_ptm_rows()[0]:
        print("Note: this Step-1 file has no missense_position_counts column, so the hotspot "
              "p-value/FDR columns will be blank. Re-run Step 1 to fill them.")


def parse_total_cosmic_missense_patients(uniprot):
    """Return the total number of distinct COSMIC patients with any missense
    mutation in this protein's gene, regardless of the hotspot recurrence
    threshold, or None if not available."""
    for row in get_ptm_rows():
        if row.get("uniprot_id") == uniprot:
            value = row.get("total_cosmic_missense_patients", "")
            if value and value.strip():
                return int(float(value))
            return None

    return None


find_model_file = find_canonical_cif


def format_mutations(hits):
    """Format mutation hits as a comma-separated string with distances and PAE scores."""
    if not hits:
        return ""
    parts = []
    for hit in sorted(hits, key=lambda h: (h["mutation_pos"], h["mutation"])):
        entry = f"{hit['mutation']}-{hit['distance']:.2f}Å"
        if hit.get("pae") is not None:
            entry += f"(PAE:{hit['pae']:.1f})"
        parts.append(entry)
    return ", ".join(parts)


def linear_distances(hits, ptm_pos):
    """Compute linear (sequence) distances between unique mutation positions and a PTM site
    (or, in mutation-clustering mode, the anchor mutation's position)."""
    if not hits:
        return ""
    seen = set()
    distances = []
    for hit in sorted(hits, key=lambda h: (h["mutation_pos"], h["mutation"])):
        pos = hit["mutation_pos"]
        if pos not in seen:
            seen.add(pos)
            distances.append(abs(pos - int(ptm_pos)))
    return ",".join(str(d) for d in distances)


def unique_mutation_position_count(hits):
    """Count distinct mutation positions in a list of hits."""
    return len({hit["mutation_pos"] for hit in hits})

def mutation_at_ptm_site(hits, ptm_pos):
    """Check whether any mutation hit is located at the PTM site itself."""
    return 'yes' if any(hit['mutation_pos'] == int(ptm_pos) for hit in hits) else 'no'

def total_patient_count(hits, patient_counts):
    """Sum COSMIC patient counts across all hits, looking each up by its
    (mutation, position) with any "(isoform?)" tag stripped."""
    total = 0
    for hit in hits:
        mutation = hit["mutation"].replace("(isoform?)", "")
        total += patient_counts.get((mutation, hit["mutation_pos"]), 0)
    return total


CANCER_KEYWORDS = {
    "cancer", "carcinoma", "sarcoma", "lymphoma", "leukemia", "leukaemia",
    "melanoma", "glioma", "glioblastoma", "myeloma", "blastoma", "tumor",
    "tumour", "neoplasm", "mesothelioma", "neuroblastoma", "adenoma",
}


def parse_ptm_disease_map(uniprot):
    """Map each 'S473:Phosphorylation' site key to its diseases (deduplicated,
    in source order), from Step 1's ptm_disease_pairs column."""
    result: dict[str, list[str]] = {}
    for row in get_ptm_rows():
        if row.get("uniprot_id") != uniprot:
            continue
        for entry in (row.get("ptm_disease_pairs", "") or "").split(";"):
            entry = entry.strip()
            if " | " not in entry:
                continue
            site_type, disease = entry.split(" | ", 1)
            disease = disease.strip()
            diseases = result.setdefault(site_type.strip(), [])
            if disease and disease not in diseases:
                diseases.append(disease)
    return result


def cancer_diseases(diseases):
    """Keep only the cancer-related diseases, joined for output."""
    return "; ".join(d for d in diseases if any(kw in d.lower() for kw in CANCER_KEYWORDS))


def parse_ptm_diseases(uniprot, ptm_site, ptm_type):
    """Extract cancer-related disease associations for a PTM site."""
    return cancer_diseases(parse_ptm_disease_map(uniprot).get(f"{ptm_site}:{ptm_type}", []))


def parse_psp_site_scores(uniprot):
    """Map 'S473:Phosphorylation' -> (LTP, HTP, CST) evidence counts, from Step 1's
    psp_site_scores column ('S473:Phosphorylation=12/40/3; ...'). Empty for PTMD."""
    result: dict[str, tuple[int, int, int]] = {}
    for row in get_ptm_rows():
        if row.get("uniprot_id") != uniprot:
            continue
        for entry in (row.get("psp_site_scores", "") or "").split(";"):
            site_key, sep, counts = entry.strip().rpartition("=")
            parts = counts.split("/")
            if sep and len(parts) == 3 and all(p.isdigit() for p in parts):
                result[site_key] = (int(parts[0]), int(parts[1]), int(parts[2]))
    return result

def parse_ptm_known_disruptions(uniprot):
    """Return dict mapping 'S516:Phosphorylation' -> set of known disrupting mutations for this protein.

    Reads the ptm_known_disruptions column produced by step 1, which encodes entries as
    'S516:Phosphorylation>D120N,E127D; K43:Ubiquitination>R40Q'.
    """
    result = {}
    for row in get_ptm_rows():
        if row.get("uniprot_id") != uniprot:
            continue
        field = row.get("ptm_known_disruptions", "") or ""
        if not field or field.strip() in ("", "nan"):
            continue
        for entry in field.split(";"):
            entry = entry.strip()
            if ">" not in entry:
                continue
            site_full, muts_str = entry.split(">", 1)
            mutations = {m.strip() for m in muts_str.split(",") if m.strip()}
            key = site_full.strip()
            result[key] = result.get(key, set()) | mutations
    return result




def main():
    """Main entry point: parse CLI args and run the PTM-proximity or mutation-clustering pipeline."""
    global DISTANCE_CUTOFF, PTM_TSV_PATH

    parser = argparse.ArgumentParser(description="Scan AFDB models for nearby mutations.")
    parser.add_argument("--uniprot", help="Limit processing to a single UniProt ID.")
    parser.add_argument(
        "--mode",
        choices=["ptm-proximity", "mutation-clustering"],
        default="ptm-proximity",
        help=(
            "'ptm-proximity' (default) finds cancer mutations clustering near PTM sites. "
            "'mutation-clustering' finds recurrent mutations that cluster together in 3D "
            "space, with no PTM anchor."
        ),
    )
    parser.add_argument(
        "--ptm-source",
        choices=PTM_SOURCES,
        default=DEFAULT_PTM_SOURCE,
        help="PTM site data for ptm-proximity mode: 'ptmd' (default) or 'psp' (PhosphoSitePlus)",
    )
    parser.add_argument(
        "--mutation-source",
        choices=MUTATION_SOURCES,
        default=DEFAULT_MUTATION_SOURCE,
        help="Which mutation source's step-1 file and outputs to use: 'cosmic' (default) or 'clinvar'",
    )
    parser.add_argument(
        "--output-dir",
        default=str(DEFAULT_OUTPUT_DIR),
        help="Directory for output files (default: Output/)",
    )
    parser.add_argument(
        "--cutoff",
        type=float,
        default=DISTANCE_CUTOFF,
        help=f"Distance cutoff in Angstroms (default: {DISTANCE_CUTOFF})",
    )
    parser.add_argument(
        "--min-plddt",
        type=float,
        default=None,
        help="Exclude positions with pLDDT below this threshold (default: disabled)",
    )
    parser.add_argument(
        "--max-pae",
        type=float,
        default=None,
        help="Exclude mutation pairs with PAE above this threshold (default: disabled)",
    )
    args = parser.parse_args()
    DISTANCE_CUTOFF = args.cutoff
    MIN_PLDDT = args.min_plddt or 0
    MAX_PAE = args.max_pae
    # Each mode reads its own Step-1 output file -- must be set before any
    # parsing helper (which all read PTM_TSV_PATH via get_ptm_rows()) runs.
    PTM_TSV_PATH = hotspots_tsv_path(PROJECT_ROOT, args.mode, args.ptm_source, args.mutation_source)
    is_psp = args.ptm_source == "psp"
    source_label = "PhosphoSitePlus" if is_psp else "PTMD"
    if MIN_PLDDT > 0:
        print(f"pLDDT filter: excluding positions below {MIN_PLDDT}")
    if MAX_PAE is not None:
        print(f"PAE filter: excluding pairs above {MAX_PAE}")

    output_dir = Path(args.output_dir)
    ptm_paths = ptm_output_paths(output_dir, args.ptm_source, args.mutation_source)
    OUTPUT_PATH = ptm_paths["db"]
    LONG_OUTPUT_PATH = ptm_paths["long"]
    SKIPPED_PATH = ptm_paths["skipped"]
    cluster_paths = cluster_output_paths(output_dir, args.mutation_source)
    CLUSTER_OUTPUT_PATH = cluster_paths["db"]
    CLUSTER_LONG_PATH = cluster_paths["long"]
    CLUSTER_SKIPPED_PATH = cluster_paths["skipped"]
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    SKIPPED_PATH.parent.mkdir(parents=True, exist_ok=True)

    SKIP_HEADER = ["UniProt", "gene", "ptm_site", "ptm_type", "skip_reason", "detail"]

    def write_skips(skip_writer, uniprot, gene, ptm_entries, reason, detail):
        """Log a skip reason for every PTM entry of a protein."""
        for ptm_site, _, ptm_type in ptm_entries:
            skip_writer.writerow([uniprot, gene, ptm_site, ptm_type, reason, detail])

    def write_skip(skip_writer, uniprot, gene, ptm_site, ptm_type, reason, detail):
        """Log a skip reason for a single PTM site."""
        skip_writer.writerow([uniprot, gene, ptm_site, ptm_type, reason, detail])


    dirs_present = {d.name for d in MODELS_ROOT.iterdir() if d.is_dir()}

    # ── Mutation-clustering mode ──────────────────────────────────────────────────
    if args.mode == "mutation-clustering":
        CLUSTER_OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)

        all_cluster_uniprots = {row["uniprot_id"] for row in get_ptm_rows() if row.get("uniprot_id")}

        long_handle = CLUSTER_LONG_PATH.open("w", encoding="utf-16", newline="")
        long_writer = csv.writer(long_handle, delimiter="\t")
        long_writer.writerow([
            "UniProt", "gene", "anchor_mutation", "anchor_position",
            "mutation", "mutation_position", "sequence_distance",
            "distance_angstrom", "pair_pae", "patient_count", "mutation_plddt",
            "cosmic_anchor_mutation", "cosmic_mutation",
            "anchor_hotspot_pvalue", "anchor_hotspot_fdr", "mutation_hotspot_pvalue", "mutation_hotspot_fdr",
        ])

        try:
            with CLUSTER_OUTPUT_PATH.open("w", encoding="utf-16", newline="") as handle, \
                 CLUSTER_SKIPPED_PATH.open("w", encoding="utf-16", newline="") as skip_handle:

                writer = csv.writer(handle, delimiter="\t")
                skip_writer = csv.writer(skip_handle, delimiter="\t")

                writer.writerow([
                    "UniProt",
                    "gene",
                    "anchor_mutation",
                    "anchor_position",
                    "anchor_plddt",
                    "mutations_within_5_positions",
                    "mutation_count_within_5_positions",
                    "unique_mutation_position_count_within_5_positions",
                    "nearby_muts_total_patient_count",
                    "mutations_more_than_5_positions",
                    "mutation_count_more_than_5_positions",
                    "unique_mutation_position_count_more_than_5_positions",
                    "distant_muts_total_patient_count",
                    "morethan5_linear_distance",
                    "cosmic_anchor_mutation",
                    "anchor_hotspot_pvalue",
                    "anchor_hotspot_fdr",
                ])
                skip_writer.writerow(["UniProt", "gene", "skip_reason", "detail"])

                warn_missing_missense_counts()

                # Log proteins in input with no downloaded directory
                for uniprot in sorted(all_cluster_uniprots - dirs_present):
                    if args.uniprot and uniprot != args.uniprot:
                        continue
                    gene = parse_gene_name(uniprot)
                    skip_writer.writerow([uniprot, gene, "no_afdb_directory",
                                           "protein not found in AlphaFold DB (no download directory)"])

                # Only scan directories relevant to this mode's target proteins -- cif_models/
                # is a shared download cache, and may also hold structures downloaded for the
                # other mode or an earlier run's protein set.
                uniprot_dirs = [d for d in sorted(MODELS_ROOT.iterdir())
                                if d.is_dir() and d.name in all_cluster_uniprots]
                for uniprot_dir in tqdm(uniprot_dirs, desc="Scanning structures"):
                    uniprot = uniprot_dir.name
                    if args.uniprot and uniprot != args.uniprot:
                        continue
                    gene = parse_gene_name(uniprot)
                    mutation_entries = parse_mutation_positions(uniprot=uniprot)
                    if len(mutation_entries) < 2:
                        continue

                    model_file = find_model_file(uniprot_dir)
                    if model_file is None:
                        skip_writer.writerow([uniprot, gene, "no_canonical_cif",
                                               "AFDB has only isoform models, no canonical sequence model"])
                        tqdm.write(f"  {uniprot}: no canonical CIF file found")
                        continue

                    chain = load_first_chain(model_file)
                    if chain is None:
                        continue

                    pos_to_aa = get_residue_aa_map(chain)

                    plddt_map = get_plddt_map(chain)

                    mutation_entries = tag_uncertain_mutations(uniprot, mutation_entries, pos_to_aa)
                    cosmic_labels = parse_cosmic_labels(uniprot)
                    if MIN_PLDDT > 0:
                        before = len(mutation_entries)
                        mutation_entries = [(m, p) for m, p in mutation_entries
                                            if plddt_map.get(p, 0) >= MIN_PLDDT]
                        if before != len(mutation_entries):
                            tqdm.write(f"  {uniprot}: filtered {before - len(mutation_entries)} "
                                       f"mutations below pLDDT {MIN_PLDDT}")

                    if len(mutation_entries) < 2:
                        continue

                    patient_counts = parse_mutation_patient_counts(uniprot)
                    pae_matrix = load_pae_matrix(uniprot_dir)
                    clusters = find_mutation_clusters(chain, mutation_entries, pae_matrix=pae_matrix, cutoff=DISTANCE_CUTOFF, max_pae=MAX_PAE)
                    significance = hotspot_significance(
                        get_ca_coord_map(chain), pos_to_aa, parse_missense_position_counts(uniprot),
                    ) if clusters else {}

                    def sig_values(pos, significance=significance):
                        return significance_values(significance, pos)

                    for (anchor_mut, anchor_pos), nearby in sorted(clusters.items(), key=lambda x: (x[0][1], x[0][0])):
                        anchor_plddt_val = plddt_map.get(anchor_pos)
                        within_5 = [hit for hit in nearby if abs(hit["mutation_pos"] - anchor_pos) <= 5]
                        beyond_5 = [hit for hit in nearby if abs(hit["mutation_pos"] - anchor_pos) > 5]
                        writer.writerow([
                            uniprot,
                            gene,
                            anchor_mut,
                            anchor_pos,
                            f"{anchor_plddt_val:.1f}" if anchor_plddt_val is not None else "",
                            format_mutations(within_5),
                            len(within_5),
                            unique_mutation_position_count(within_5),
                            total_patient_count(within_5, patient_counts),
                            format_mutations(beyond_5),
                            len(beyond_5),
                            unique_mutation_position_count(beyond_5),
                            total_patient_count(beyond_5, patient_counts),
                            linear_distances(beyond_5, anchor_pos),
                            cosmic_label(anchor_mut, cosmic_labels),
                            *sig_values(anchor_pos),
                        ])

                        for hit in sorted(nearby, key=lambda h: (h["mutation_pos"], h["mutation"])):
                            mut_clean = hit["mutation"].replace("(isoform?)", "")
                            mut_plddt_val = plddt_map.get(hit["mutation_pos"])
                            long_writer.writerow([
                                uniprot,
                                gene,
                                anchor_mut,
                                anchor_pos,
                                hit["mutation"],
                                hit["mutation_pos"],
                                abs(hit["mutation_pos"] - anchor_pos),
                                f"{hit['distance']:.2f}",
                                f"{hit['pae']:.1f}" if hit["pae"] is not None else "",
                                patient_counts.get((mut_clean, hit["mutation_pos"]), 0),
                                f"{mut_plddt_val:.1f}" if mut_plddt_val is not None else "",
                                cosmic_label(anchor_mut, cosmic_labels),
                                cosmic_label(hit["mutation"], cosmic_labels),
                                *sig_values(anchor_pos),
                                *sig_values(hit["mutation_pos"]),
                            ])
        finally:
            long_handle.close()

        print(f"Wrote mutation cluster data to {CLUSTER_OUTPUT_PATH}")
        print(f"Wrote long-format cluster pairs to {CLUSTER_LONG_PATH}")
        print(f"Wrote skipped proteins to {CLUSTER_SKIPPED_PATH}")

    # ── PTM-proximity mode (default) ──────────────────────────────────────────────
    else:
        # Collect all UniProt IDs in the PTM TSV to catch proteins with no directory at all
        all_ptm_uniprots = {row["uniprot_id"] for row in get_ptm_rows() if row.get("uniprot_id")}

        _LONG_HEADER = [
            "gene", "uniprot_id", "ptm_position", "ptm_type", "ptm_plddt",
            "mutation", "sequence_distance", "distance_angstrom",
            "polyphen_score", "polyphen_class", "mutation_plddt", "pair_pae",
            "patient_count", "total_nearby_patient_count", "total_cosmic_missense_patients",
            "nearby_mutation_count", "confirmed_disrupting_mutation", "ptm_diseases",
            "1433_predicted", "1433_predicted_consensus", "1433_confirmed", "kinase_predictions",
            "ptm_aiupred_general", "ptm_aiupred_binding", "ptm_is_disordered", "ptm_is_binding",
            "mut_aiupred_general", "mut_aiupred_binding", "mut_is_disordered", "mut_is_binding",
            "ptm_domain", "mutation_domain", "cosmic_mutation",
            "ptm_hotspot_pvalue", "ptm_hotspot_fdr", "mutation_hotspot_pvalue", "mutation_hotspot_fdr",
        ]

        long_handle = LONG_OUTPUT_PATH.open("w", encoding="utf-16", newline="")
        long_writer = csv.writer(long_handle, delimiter="\t")
        long_writer.writerow(_LONG_HEADER)

        try:
            with OUTPUT_PATH.open("w", encoding="utf-16", newline="") as handle, \
                 SKIPPED_PATH.open("w", encoding="utf-16", newline="") as skip_handle:

                writer = csv.writer(handle, delimiter="\t")
                skip_writer = csv.writer(skip_handle, delimiter="\t")

                writer.writerow([
                    "UniProt",
                    "gene",
                    "ptm_site",
                    "ptm_type",
                    "mutations_within_5_positions",
                    "mutation_count_within_5_positions",
                    "unique_mutation_position_count_within_5_positions",
                    "nearby_muts_total_patient_count",
                    "mutations_more_than_5_positions",
                    "mutation_count_more_than_5_positions",
                    "unique_mutation_position_count_more_than_5_positions",
                    "distant_muts_total_patient_count",
                    "morethan5_linear_distance",
                    "mutation_at_ptm_site",
                    "confirmed_disrupting_mutations",
                    "ptm_diseases",
                    "total_cosmic_missense_patients",
                    "ptm_hotspot_pvalue",
                    "ptm_hotspot_fdr",
                    *(PSP_WIDE_COLUMNS if is_psp else []),
                ])
                skip_writer.writerow(SKIP_HEADER)

                warn_missing_missense_counts()
                # Proteins in PTM TSV with no downloaded directory at all (NO_ENTRY from AFDB)
                for uniprot in sorted(all_ptm_uniprots - dirs_present):
                    if args.uniprot and uniprot != args.uniprot:
                        continue
                    gene = parse_gene_name(uniprot)
                    ptm_entries = parse_ptm_entries(uniprot)
                    write_skips(skip_writer, uniprot, gene, ptm_entries, "no_afdb_directory",
                                "protein not found in AlphaFold DB (no download directory)")

                # Only scan directories relevant to this mode's target proteins -- cif_models/
                # is a shared download cache, and may also hold structures downloaded for the
                # other mode or an earlier run's protein set.
                uniprot_dirs = [d for d in sorted(MODELS_ROOT.iterdir())
                                if d.is_dir() and d.name in all_ptm_uniprots]
                for uniprot_dir in tqdm(uniprot_dirs, desc="Scanning structures"):
                    uniprot = uniprot_dir.name
                    if args.uniprot and uniprot != args.uniprot:
                        continue
                    gene = parse_gene_name(uniprot)
                    ptm_entries = parse_ptm_entries(uniprot)
                    if not ptm_entries:
                        write_skip(skip_writer, uniprot, gene, "", "",
                                   "no_ptm_entries",
                                   f"no PTM sites parsed from {source_label} data for this protein")
                        continue
                    mutation_entries = parse_mutation_positions(uniprot=uniprot)
                    known_disruptions = parse_ptm_known_disruptions(uniprot)
                    disease_map = parse_ptm_disease_map(uniprot)
                    site_scores = parse_psp_site_scores(uniprot) if is_psp else {}
                    if not mutation_entries:
                        write_skips(skip_writer, uniprot, gene, ptm_entries, "no_mutation_entries",
                                    "no COSMIC hotspot mutations parsed for this protein")
                        continue

                    model_file = find_model_file(uniprot_dir)
                    if model_file is None:
                        write_skips(skip_writer, uniprot, gene, ptm_entries, "no_canonical_cif",
                                    "AFDB has only isoform models, no canonical sequence model")
                        tqdm.write(f"  {uniprot}: no canonical CIF file found")
                        continue

                    chain = load_first_chain(model_file)
                    if chain is None:
                        write_skips(skip_writer, uniprot, gene, ptm_entries, "cif_parse_failed",
                                    "canonical CIF file exists but could not be parsed")
                        continue

                    # Build residue -> 1-letter AA map for mismatch checking
                    pos_to_aa = get_residue_aa_map(chain)

                    plddt_map = get_plddt_map(chain)
                    ca_coords = get_ca_coord_map(chain)

                    mutation_entries = tag_uncertain_mutations(uniprot, mutation_entries, pos_to_aa)
                    cosmic_labels = parse_cosmic_labels(uniprot)

                    if MIN_PLDDT > 0:
                        before_muts = len(mutation_entries)
                        mutation_entries = [(m, p) for m, p in mutation_entries
                                            if plddt_map.get(p, 0) >= MIN_PLDDT]
                        before_ptms = len(ptm_entries)
                        ptm_entries = [(s, p, t) for s, p, t in ptm_entries
                                       if plddt_map.get(p, 0) >= MIN_PLDDT]
                        filtered = (before_muts - len(mutation_entries)) + (before_ptms - len(ptm_entries))
                        if filtered:
                            tqdm.write(f"  {uniprot}: filtered {before_muts - len(mutation_entries)} mutations, "
                                       f"{before_ptms - len(ptm_entries)} PTMs below pLDDT {MIN_PLDDT}")

                    patient_counts = parse_mutation_patient_counts(uniprot)
                    total_missense_patients = parse_total_cosmic_missense_patients(uniprot)

                    pae_matrix = load_pae_matrix(uniprot_dir)
                    significance = hotspot_significance(
                        ca_coords, pos_to_aa, parse_missense_position_counts(uniprot),
                    )

                    def sig_values(pos, significance=significance):
                        return significance_values(significance, pos)

                    for ptm_site, ptm_position, ptm_type in ptm_entries:
                        if ptm_position not in pos_to_aa:
                            write_skip(skip_writer, uniprot, gene, ptm_site, ptm_type,
                                       "position_not_in_structure",
                                       f"position {ptm_position} beyond canonical sequence length {max(pos_to_aa) if pos_to_aa else '?'}")
                            continue

                        struct_aa = pos_to_aa[ptm_position]
                        ptm_aa = ptm_site[0]
                        if struct_aa != ptm_aa:
                            write_skip(skip_writer, uniprot, gene, ptm_site, ptm_type,
                                       "residue_mismatch",
                                       f"{source_label}={ptm_aa}{ptm_position} but canonical structure has {struct_aa}{ptm_position}")
                            continue

                        nearby = find_nearby_mutations(chain, ptm_position, mutation_entries, pae_matrix=pae_matrix, cutoff=DISTANCE_CUTOFF, max_pae=MAX_PAE,
                                                       ca_coords=ca_coords)
                        if not nearby:
                            detail = f"no mutations within {DISTANCE_CUTOFF:.0f}A of position {ptm_position}"
                            if MAX_PAE is not None:
                                detail += f" (or all excluded by the max PAE {MAX_PAE} filter)"
                            write_skip(skip_writer, uniprot, gene, ptm_site, ptm_type,
                                       "no_nearby_mutations", detail)
                            continue
                        within_5 = [hit for hit in nearby if abs(hit["mutation_pos"] - ptm_position) <= 5]
                        beyond_5 = [hit for hit in nearby if abs(hit["mutation_pos"] - ptm_position) > 5]
                        site_key = f"{ptm_site}:{ptm_type}" if ptm_type else ptm_site
                        disrupting_set = known_disruptions.get(site_key, set())
                        confirmed = [hit for hit in nearby if hit["mutation"].replace("(isoform?)", "") in disrupting_set]
                        site_diseases = disease_map.get(f"{ptm_site}:{ptm_type}", [])
                        ptm_diseases_str = cancer_diseases(site_diseases)
                        psp_values = []
                        if is_psp:
                            ltp, htp, cst = site_scores.get(site_key, ("", "", ""))
                            psp_values = [ltp, htp, cst, "yes" if site_diseases else "no",
                                          "; ".join(site_diseases)]
                        writer.writerow([
                            uniprot,
                            gene,
                            ptm_site,
                            ptm_type,
                            format_mutations(within_5),
                            len(within_5),
                            unique_mutation_position_count(within_5),
                            total_patient_count(within_5, patient_counts),
                            format_mutations(beyond_5),
                            len(beyond_5),
                            unique_mutation_position_count(beyond_5),
                            total_patient_count(beyond_5, patient_counts),
                            linear_distances(beyond_5, ptm_position),
                            mutation_at_ptm_site(within_5, ptm_position),
                            format_mutations(confirmed),
                            ptm_diseases_str,
                            total_missense_patients,
                            *sig_values(ptm_position),
                            *psp_values,
                        ])

                        if long_writer is not None:
                            ptm_plddt_val = plddt_map.get(ptm_position)
                            ptm_plddt_str = f"{ptm_plddt_val:.1f}" if ptm_plddt_val is not None else ""
                            nearby_total_pts = total_patient_count(nearby, patient_counts)
                            m_site = SITE_RE.match(ptm_site) if ptm_site else None
                            is_st = bool(m_site and m_site.group(1) in ("S", "T"))
                            for hit in sorted(nearby, key=lambda h: (h["mutation_pos"], h["mutation"])):
                                mut_clean = hit["mutation"].replace("(isoform?)", "")
                                mut_plddt_val = plddt_map.get(hit["mutation_pos"])
                                long_writer.writerow([
                                    gene,
                                    uniprot,
                                    ptm_site,
                                    ptm_type,
                                    ptm_plddt_str,
                                    hit["mutation"],
                                    abs(hit["mutation_pos"] - ptm_position),
                                    f"{hit['distance']:.2f}",
                                    "",  # polyphen_score (filled by step 4)
                                    "",  # polyphen_class (filled by step 4)
                                    f"{mut_plddt_val:.1f}" if mut_plddt_val is not None else "",
                                    f"{hit['pae']:.1f}" if hit["pae"] is not None else "",
                                    patient_counts.get((mut_clean, hit["mutation_pos"]), 0),
                                    nearby_total_pts,
                                    total_missense_patients if total_missense_patients is not None else "",
                                    len(nearby),
                                    # PSP has no literature-confirmed disruptions -- blank, not "no"
                                    "" if is_psp else ("yes" if mut_clean in disrupting_set else "no"),
                                    ptm_diseases_str,
                                    "",  # 1433_predicted (filled by step 4)
                                    "",  # 1433_predicted_consensus (filled by step 4)
                                    "",  # 1433_confirmed (filled by step 4)
                                    "",  # kinase_predictions (filled by step 4)
                                    "",  # ptm_aiupred_general (filled by step 4)
                                    "",  # ptm_aiupred_binding (filled by step 4)
                                    "",  # ptm_is_disordered (filled by step 4)
                                    "",  # ptm_is_binding (filled by step 4)
                                    "",  # mut_aiupred_general (filled by step 4)
                                    "",  # mut_aiupred_binding (filled by step 4)
                                    "",  # mut_is_disordered (filled by step 4)
                                    "",  # mut_is_binding (filled by step 4)
                                    "",  # ptm_domain (filled by step 4)
                                    "",  # mutation_domain (filled by step 4)
                                    cosmic_label(hit["mutation"], cosmic_labels),
                                    *sig_values(ptm_position),
                                    *sig_values(hit["mutation_pos"]),
                                ])

            print(f"Wrote nearby mutation data to {OUTPUT_PATH}")
            print(f"Wrote skipped PTMs to {SKIPPED_PATH}")
            print(f"Wrote long-format PTM-mutation pairs to {LONG_OUTPUT_PATH}")
        finally:
            long_handle.close()


if __name__ == "__main__":
    main()
