"""Unit tests for scripts/hotspot_significance.py and scripts/r_compat.py.

Reference values come from Dr. Piccolo's R output (PTEN, three AlphaFold
Server seeds) and from R itself, so these pin the port to R's behaviour.
"""
import math

import numpy as np
import pandas as pd
import pytest
from conftest import import_script

r_compat = import_script("r_compat.py")
hs = import_script("hotspot_significance.py")
export = import_script("export_ca_coordinates.py")


# ── r_compat ─────────────────────────────────────────────────────────────────

def test_rrandom_matches_r_sample():
    # R: set.seed(1); sample(10)
    assert (r_compat.RRandom(1).sample_int(10) + 1).tolist() == [9, 4, 7, 1, 2, 5, 3, 10, 6, 8]


def test_rrandom_sample_is_a_permutation():
    perm = r_compat.RRandom(7).sample_int(500)
    assert sorted(perm.tolist()) == list(range(500))


def test_p_adjust_bh_matches_r():
    # R: p.adjust(c(0.01, 0.04, 0.03, 0.02, 0.5), "BH")
    out = r_compat.p_adjust_bh([0.01, 0.04, 0.03, 0.02, 0.5])
    assert np.allclose(out, [0.05, 0.05, 0.05, 0.05, 0.5])


def test_p_adjust_bh_keeps_na_and_excludes_it_from_n():
    out = r_compat.p_adjust_bh([0.01, np.nan, 0.02])
    assert math.isnan(out[1])
    assert np.allclose(out[[0, 2]], [0.02, 0.02])


def test_p_adjust_bh_single_value_unchanged():
    assert r_compat.p_adjust_bh([0.3]).tolist() == [0.3]


@pytest.mark.parametrize("pvals, expected", [
    ([0.0001, 0.0001, 0.0001], 0.00010010318292382358),
    ([0.0002, 0.0003, 0.0003], 0.00025776334946042),
    ([0.6505, 0.6723, 0.7226], 0.7224623679271382),
    ([0.423, 0.423, 0.423], 0.5723479587651938),
])
def test_p_hmp_matches_r(pvals, expected):
    assert r_compat.p_hmp(pvals, L=3) == pytest.approx(expected, rel=1e-12)


def test_p_hmp_nan_and_too_many():
    assert math.isnan(r_compat.p_hmp([0.1, float("nan")], L=2))
    with pytest.raises(ValueError):
        r_compat.p_hmp([0.1, 0.2, 0.3], L=2)


def test_r_sd_matches_r():
    assert r_compat.r_sd([0.0002, 0.0003, 0.0003]) == 5.773502691896256e-05
    assert r_compat.r_sd([0.6505, 0.6723, 0.7226]) == 0.03697688467137276
    assert math.isnan(r_compat.r_sd([1.0]))


# ── hotspot_significance ─────────────────────────────────────────────────────

def _line_protein(n=60, spacing=3.8):
    """A straight chain of n residues along x, spacing Angstroms apart."""
    return pd.DataFrame({
        "position": np.arange(1, n + 1),
        "residue": ["A"] * n,
        "x": np.arange(n) * spacing, "y": 0.0, "z": 0.0,
        "plddt": 90.0,
    })


def test_clustered_mutations_are_hotspots():
    ca = _line_protein()
    weights = {10: 20, 11: 25, 12: 20, 45: 1}
    res = hs.score_structure(ca, weights, n_perm=999)
    t = res.table.set_index("position")
    assert t.loc[11, "is_hotspot"]
    assert not t.loc[55, "is_hotspot"]
    assert t.loc[11, "hotspot_pvalue"] == pytest.approx(1 / 1000)
    assert res.overall_p < 0.05
    assert res.skipped is None


def test_pvalues_bounded_by_permutation_count():
    res = hs.score_structure(_line_protein(), {5: 3, 30: 2}, n_perm=99)
    p = res.table["hotspot_pvalue"]
    assert p.min() >= 1 / 100 and p.max() <= 1


def test_too_few_mutations_is_skipped():
    res = hs.score_structure(_line_protein(), {5: 1})
    assert res.skipped
    assert res.table["hotspot_pvalue"].isna().all()
    assert res.n_hotspots == 0


def test_permutation_source_reused_for_same_length():
    src = hs.PermutationSource()
    assert src.get(20, 50) is src.get(20, 50)


def test_numpy_permutations_are_permutations():
    idx = hs.PermutationSource(exact_r=False).get(30, 1500)
    assert idx.shape == (30, 1500)
    assert (np.sort(idx, axis=0) == np.arange(30)[:, None]).all()


def test_run_significance_single_structure_uses_its_own_values():
    ca = _line_protein()
    weights = {10: 20, 11: 25, 12: 20}
    summary, results = hs.run_significance([ca], weights, n_perm=199, log_cb=lambda _m: None)
    assert summary["n_seeds"].eq(1).all()
    assert np.array_equal(summary["hotspot_pvalue"], results[0].table["hotspot_pvalue"])
    assert np.array_equal(summary["hotspot_fdr"], results[0].table["fdr"])


def test_run_significance_combines_structures():
    ca1 = _line_protein()
    ca2 = ca1.copy()
    ca2["y"] = 0.5  # a rigid shift: same distances, so the same p-values
    weights = {10: 20, 11: 25, 12: 20}
    summary, results = hs.run_significance([ca1, ca2], weights, seeds=[1, 2], n_perm=199, log_cb=lambda _m: None)
    assert summary["n_seeds"].eq(2).all()
    p = results[0].table["hotspot_pvalue"].iloc[10]
    assert summary["hotspot_pvalue"].iloc[10] == pytest.approx(r_compat.p_hmp([p, p], L=2))
    assert summary["hotspot_pvalue_sd"].iloc[10] == 0


# ── export_ca_coordinates integration helpers ───────────────────────────────

def test_seed_labels_from_alphafold_server_names(tmp_path):
    paths = [tmp_path / "fold_pten_seed3_model_0.cif", tmp_path / "fold_pten_seed1_model_0.cif"]
    assert export._seed_labels(paths) == [3, 1]
    assert export._seed_labels([tmp_path / "a.cif", tmp_path / "b.cif"]) == [1, 2]


def test_significance_palette_steps_at_threshold():
    palette = export.significance_palette()
    assert palette == "0,#FFFFFF:1.3010,#FFFFFF:1.3011,#FCBBA1:2.6990,#EF3B2C:4.0000,#99000D"
    key = export.build_significance_key_lines()[0]
    assert key == "key #FFFFFF:n.s. #FCBBA1:0.05 #EF3B2C:0.002 #99000D:0.0001"


def test_load_seed_structure_rejects_different_protein(tmp_path, monkeypatch):
    path = tmp_path / "other.cif"
    path.write_text("")
    monkeypatch.setattr(export, "_load_ca_from_cif", lambda _p: [
        {"residue": "A", "position": 1, "x": 0, "y": 0, "z": 0, "plddt": 90},
    ])
    with pytest.raises(ValueError, match="same residues"):
        export._load_seed_structure(path, [1, 2])


# ── Step 3 integration ───────────────────────────────────────────────────────

step3 = import_script("3_find_nearby_mutations.py")


def test_step3_parses_missense_position_counts():
    step3._PTM_ROWS = [
        {"uniprot_id": "P1", "missense_position_counts": "5:3; 12:1; 5:2"},
        {"uniprot_id": "P2", "missense_position_counts": ""},
    ]
    try:
        assert step3.parse_missense_position_counts("P1") == {5: 5, 12: 1}
        assert step3.parse_missense_position_counts("P2") == {}
        assert step3.parse_missense_position_counts("P9") is None
    finally:
        step3._PTM_ROWS = None


def test_step3_old_step1_file_gives_none():
    step3._PTM_ROWS = [{"uniprot_id": "P1", "mutations_on_protein": "R5A (3)"}]
    try:
        assert step3.parse_missense_position_counts("P1") is None
    finally:
        step3._PTM_ROWS = None


def test_step3_hotspot_significance_from_ca_coords():
    ca = {p: np.array([3.8 * (p - 1), 0.0, 0.0]) for p in range(1, 61)}
    aa = {p: "A" for p in ca}
    sig = step3.hotspot_significance(ca, aa, {10: 20, 11: 25, 12: 20})
    assert set(sig) == set(ca)
    p11, fdr11 = sig[11]
    assert p11 < 0.001 and fdr11 < 0.05
    assert sig[55][1] >= 0.05
    assert step3.hotspot_significance(ca, aa, None) == {}
    assert step3.hotspot_significance(ca, aa, {10: 1}) == {}, "fewer than 2 hits -> no test"


@pytest.mark.parametrize("value, text", [(0.0001, "0.0001"), (0.65049, "0.6505"), (1.0, "1"),
                                         (None, ""), (float("nan"), "")])
def test_step3_format_significance(value, text):
    assert step3.format_significance(value) == text


def test_step3_significance_values():
    sig = {12: (0.0004, 0.0123456)}
    assert step3.significance_values(sig, 12) == ["0.0004", "0.01235"]
    assert step3.significance_values(sig, 13) == ["", ""]
    assert step3.significance_values({}, 12) == ["", ""]


def test_significance_key_title_follows_metric():
    assert "Hotspot FDR" in export.build_significance_key_lines()[1]
    assert "Hotspot p-value" in export.build_significance_key_lines("pvalue")[1]
    assert export.build_significance_key_lines("pvalue")[0] == export.build_significance_key_lines()[0]


def test_run_export_rejects_unknown_significance_metric():
    with pytest.raises(ValueError, match="significance metric"):
        export.run_export(uniprot="P04637", significance_heatmap=True, significance_metric="q")
