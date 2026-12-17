"""Per-residue mutation-hotspot significance: a permutation test on 3D clustering.

Python port of the analysis in Dr. Piccolo's R scripts (Cluster_Mutations.R and
Aggregate_Results.R), working on in-memory tables instead of files, so the app
can call it directly.

Question: are there more mutated patients within `radius` Angstroms of a
residue than you would expect by chance? For one structure:

  1. Each residue's weight is its patient count (COSMIC) or submitter count
     (ClinVar); unmutated residues weigh 0. Its observed score is the summed
     weight of every residue within `radius` A of it (itself included).
  2. The weights are shuffled across residues `n_perm` times (9,999 by default)
     and every residue's score is recomputed each time.
  3. Local p-value = (shuffles scoring at least the observed score + 1) /
     (n_perm + 1). The smallest possible value is 1 / (n_perm + 1) = 0.0001.
  4. Benjamini-Hochberg FDR across all residues of the structure; a residue
     is a hotspot when FDR < 0.05.
  5. Also an overall test: is the average distance between mutation "markers"
     (one per patient) smaller than in the shuffles?

With several structures of the same protein (e.g. AlphaFold Server seeds), each
is tested separately, then each residue's p-values are combined with the
harmonic mean p-value (harmonicmeanp::p.hmp) and BH-adjusted again.

The shuffles come from numpy's generator with a fixed seed, so runs are
reproducible. Individual p-values differ from Dr. Piccolo's R output by
Monte-Carlo noise (about +/-0.002 at p = 0.05); the test itself is the same.
exact_r=True instead draws R's own shuffles (a port of R's random number
generator, set.seed(1) before each structure, as the R script does), which
reproduces his p-values exactly but is roughly 20x slower. It isn't used by
the app; it is kept for verifying results against his output if that's ever
needed.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable, Mapping

import numpy as np
import pandas as pd
from r_compat import RRandom, p_adjust_bh, p_hmp, r_dist_sq_fma, r_mean, r_sd

DEFAULT_RADIUS_A = 10.0
DEFAULT_PERMUTATIONS = 9999
FDR_THRESHOLD = 0.05
_PERM_BLOCK = 1000  # shuffles processed at a time (memory only; results unchanged)


@dataclass
class StructureResult:
    """One structure's permutation test.

    *table* has one row per residue: position, residue, mutation_weight,
    neighborhood_size, observed_score, hotspot_pvalue, fdr, is_hotspot (the last
    three NaN/None when the test was skipped -- see *skipped*).
    """
    table: pd.DataFrame
    overall_p: float = float("nan")
    observed_avg_distance: float = float("nan")
    expected_avg_distance: float = float("nan")
    skipped: str | None = None

    @property
    def n_hotspots(self) -> int:
        return int(self.table["is_hotspot"].fillna(False).astype(bool).sum())


class PermutationSource:
    """Shuffle orders for the permutation test, as an (n_residues x n_perm) index
    matrix. Reused across structures of the same length: R calls set.seed(1)
    before every seed, so every structure of a protein gets the same shuffles."""

    def __init__(self, exact_r: bool = False, random_state: int = 1):
        self.exact_r = exact_r
        self.random_state = random_state
        self._cache: dict[tuple[int, int], np.ndarray] = {}

    def get(self, n: int, n_perm: int) -> np.ndarray:
        key = (n, n_perm)
        if key not in self._cache:
            dtype = np.int16 if n <= np.iinfo(np.int16).max else np.int32  # keeps big proteins' cache small
            idx = np.empty((n, n_perm), dtype=dtype)
            if self.exact_r:
                rng = RRandom(self.random_state)  # set.seed(1); replicate(n_perm, sample(...))
                for k in range(n_perm):
                    idx[:, k] = rng.sample_int(n)
            else:
                gen = np.random.default_rng(self.random_state)
                for start in range(0, n_perm, _PERM_BLOCK):
                    stop = min(start + _PERM_BLOCK, n_perm)
                    base = np.broadcast_to(np.arange(n, dtype=dtype), (stop - start, n))
                    idx[:, start:stop] = gen.permuted(base, axis=1).T
            self._cache[key] = idx
        return self._cache[key]


def _distance_matrix(coords: np.ndarray, radius: float) -> np.ndarray:
    """All pairwise CA distances, with the same arithmetic as R's dist(). R's
    dist() accumulates with fused multiply-adds, which can move a distance by one
    unit in the last place; that only matters where it could flip "within
    radius", so those few pairs are redone exactly the way R does."""
    dx = coords[:, 0][:, None] - coords[:, 0][None, :]
    dy = coords[:, 1][:, None] - coords[:, 1][None, :]
    dz = coords[:, 2][:, None] - coords[:, 2][None, :]
    dist = np.sqrt(dx * dx + dy * dy + dz * dz)
    for i, j in np.argwhere(np.abs(dist - radius) < 1e-9):
        dist[i, j] = math.sqrt(r_dist_sq_fma(coords[min(i, j)], coords[max(i, j)]))
    return dist


def score_structure(
    ca_df: pd.DataFrame,
    weights: Mapping[int, float],
    radius: float = DEFAULT_RADIUS_A,
    n_perm: int = DEFAULT_PERMUTATIONS,
    permutations: PermutationSource | None = None,
) -> StructureResult:
    """Run the permutation test on one structure.

    *ca_df* needs position, residue, x, y, z (one row per residue, in the order
    the shuffles should index -- sorted by position, as the app's CA tables are).
    *weights* maps residue position -> patient (or submitter) count; positions
    not in the structure are ignored.
    """
    if permutations is None:
        permutations = PermutationSource()

    table = ca_df[["position", "residue"]].reset_index(drop=True).copy()
    w = np.array([float(weights.get(int(p), 0)) for p in table["position"]], dtype=np.float64)
    n = len(table)
    total = float(w.sum())
    table["mutation_weight"] = w

    def _skip(reason: str) -> StructureResult:
        for col in ("neighborhood_size", "observed_score", "hotspot_pvalue", "fdr"):
            if col not in table:
                table[col] = np.nan
        table["is_hotspot"] = None
        return StructureResult(table=table, skipped=reason)

    if total < 2:
        return _skip("fewer than 2 mutation hits -- not enough to test for clustering")
    if n < 2:
        return _skip("fewer than 2 residues")

    coords = ca_df[["x", "y", "z"]].to_numpy(dtype=np.float64)
    dist = _distance_matrix(coords, radius)
    is_neighbor = (dist <= radius).astype(np.float64)
    neighborhood_size = is_neighbor.sum(axis=1)
    observed = is_neighbor @ w
    table["neighborhood_size"] = neighborhood_size
    table["observed_score"] = observed

    # Average pairwise distance between markers (one per patient). Markers at the
    # same site are distance 0 from each other.
    pair_count = total * (total - 1)
    obs_avg = math.fsum(w * (dist @ w)) / pair_count

    perm_idx = permutations.get(n, n_perm)
    perm_avg = np.empty(n_perm)
    n_at_least = np.zeros(n, dtype=np.int64)
    for start in range(0, n_perm, _PERM_BLOCK):
        stop = min(start + _PERM_BLOCK, n_perm)
        shuffled = w[perm_idx[:, start:stop]]  # n x block
        perm_avg[start:stop] = (shuffled * (dist @ shuffled)).sum(axis=0) / pair_count
        n_at_least += ((is_neighbor @ shuffled) >= observed[:, None]).sum(axis=1)

    local_p = (n_at_least + 1) / (n_perm + 1)
    fdr = p_adjust_bh(local_p)
    table["hotspot_pvalue"] = local_p
    table["fdr"] = fdr
    table["is_hotspot"] = fdr < FDR_THRESHOLD
    return StructureResult(
        table=table,
        overall_p=(int(np.sum(perm_avg <= obs_avg)) + 1) / (n_perm + 1),
        observed_avg_distance=obs_avg,
        expected_avg_distance=float(np.mean(perm_avg)),
    )


def combine_structures(tables: list[pd.DataFrame], seeds: list, plddts: list[pd.Series] | None = None) -> pd.DataFrame:
    """Aggregate per-structure results into one row per residue (Aggregate_Results.R).

    Each residue's raw p-values across structures are combined with
    harmonicmeanp::p.hmp (L = number of structures that residue appears in), then
    BH-adjusted across residues. Returns position, residue, n_seeds,
    hotspot_pvalue_sd, harmonic_mean_pvalue, fdr, is_hotspot, plus plddt_mean /
    plddt_sd when *plddts* (one Series per structure, aligned with its table) is
    given. A residue with any skipped structure gets NaN, as in R.
    """
    long = []
    for i, (table, seed) in enumerate(zip(tables, seeds)):
        part = table[["position", "residue", "hotspot_pvalue"]].copy()
        part["seed"] = seed
        if plddts is not None:
            part["plddt"] = np.asarray(plddts[i], dtype=float)
        long.append(part)
    data = pd.concat(long, ignore_index=True)

    rows = []
    for (position, residue), g in data.groupby(["position", "residue"], sort=True):
        pvals = g["hotspot_pvalue"].tolist()
        row = {
            "position": position,
            "residue": residue,
            "n_seeds": g["seed"].nunique(dropna=False),
            "hotspot_pvalue_sd": r_sd(pvals),
            "harmonic_mean_pvalue": p_hmp(pvals, L=len(g)),
        }
        if plddts is not None:
            row["plddt_mean"] = r_mean(g["plddt"].tolist())
            row["plddt_sd"] = r_sd(g["plddt"].tolist())
        rows.append(row)
    out = pd.DataFrame(rows)
    out["fdr"] = p_adjust_bh(out["harmonic_mean_pvalue"].to_numpy(dtype=float))
    out["is_hotspot"] = [None if math.isnan(f) else bool(f < FDR_THRESHOLD) for f in out["fdr"]]
    return out.sort_values("position", kind="stable").reset_index(drop=True)


def run_significance(
    structures: list[pd.DataFrame],
    weights: Mapping[int, float],
    seeds: list | None = None,
    radius: float = DEFAULT_RADIUS_A,
    n_perm: int = DEFAULT_PERMUTATIONS,
    exact_r: bool = False,
    log_cb: Callable[[str], None] = print,
) -> tuple[pd.DataFrame, list[StructureResult]]:
    """Test one or more structures of the same protein and return
    (per-residue summary, per-structure results).

    The summary has position, residue, n_seeds, hotspot_pvalue, hotspot_fdr,
    is_hotspot and hotspot_pvalue_sd. With one structure, hotspot_pvalue/fdr are
    that structure's own values; with several, they are the harmonic-mean
    p-value across structures and its FDR.
    """
    if not structures:
        raise ValueError("No structures to test.")
    seeds = list(seeds) if seeds is not None else list(range(1, len(structures) + 1))
    perms = PermutationSource(exact_r=exact_r)
    results = []
    for seed, ca_df in zip(seeds, structures):
        res = score_structure(ca_df, weights, radius=radius, n_perm=n_perm, permutations=perms)
        label = f"structure {seed}" if len(structures) > 1 else "structure"
        if res.skipped:
            log_cb(f"  Significance ({label}): skipped -- {res.skipped}.")
        else:
            log_cb(
                f"  Significance ({label}): {res.n_hotspots} hotspot residue(s) at FDR < {FDR_THRESHOLD:g}; "
                f"overall clustering p = {res.overall_p:.4g} "
                f"(average marker distance {res.observed_avg_distance:.2f} A vs "
                f"{res.expected_avg_distance:.2f} A by chance)"
            )
        results.append(res)

    if len(results) == 1:
        t = results[0].table
        summary = pd.DataFrame({
            "position": t["position"],
            "residue": t["residue"],
            "n_seeds": 1,
            "hotspot_pvalue": t["hotspot_pvalue"],
            "hotspot_fdr": t["fdr"],
            "is_hotspot": t["is_hotspot"],
            "hotspot_pvalue_sd": np.nan,
        })
    else:
        plddts = [s["plddt"] for s in structures] if all("plddt" in s for s in structures) else None
        combined = combine_structures([r.table for r in results], seeds, plddts)
        summary = combined.rename(columns={"harmonic_mean_pvalue": "hotspot_pvalue", "fdr": "hotspot_fdr"})
        summary = summary[["position", "residue", "n_seeds", "hotspot_pvalue", "hotspot_fdr", "is_hotspot",
                           "hotspot_pvalue_sd"]]
        n_hot = int(summary["is_hotspot"].fillna(False).astype(bool).sum())
        log_cb(f"  Significance (combined across {len(results)} structures): "
               f"{n_hot} hotspot residue(s) at FDR < {FDR_THRESHOLD:g}")
    return summary.reset_index(drop=True), results
