"""Unit tests for scripts/cosmic_numbering.py (COSMIC -> canonical-sequence
mutation numbering) and step 1's apply_canonical_numbering, which uses it.

Sequences here are small synthetic proteins: an "isoform" with an extra
exon inserted, so positions after the insertion are shifted relative to the
canonical sequence -- the case that used to be tagged (isoform?) wholesale.
"""
import sys

import pandas as pd
import pytest
from conftest import SCRIPTS_DIR, FakeResponse

sys.path.insert(0, str(SCRIPTS_DIR))
import cosmic_numbering as cn  # noqa: E402

# Canonical: 40 residues. Isoform -2: an extra 6-residue exon ("WWWWWW")
# inserted after canonical position 10, so canonical position p > 10 is
# isoform position p + 6.
CANONICAL = "MSTAPKLRVE" + "QDGSHNCYFI" + "PTRKAELGVM" + "DNSQYHCFAW"
ISOFORM = CANONICAL[:10] + "WWWWWW" + CANONICAL[10:]
ISOFORMS = {"P12345": CANONICAL, "P12345-2": ISOFORM}


def label(seq, pos, alt="A"):
    """A mutation label whose reference residue is correct for *seq* at *pos*."""
    return f"{seq[pos - 1]}{pos}{alt}"


class TestChooseIsoform:
    def test_isoform_explaining_more_mutations_wins(self):
        muts = [label(ISOFORM, 20), label(ISOFORM, 30), label(ISOFORM, 35)]
        assert cn.choose_numbering_isoform("P12345", ISOFORMS, muts) == "P12345-2"

    def test_canonical_wins_ties(self):
        # Positions before the inserted exon read the same in both sequences
        muts = [label(CANONICAL, 3), label(CANONICAL, 8)]
        assert cn.choose_numbering_isoform("P12345", ISOFORMS, muts) == "P12345", (
            "another isoform must explain strictly MORE mutations than the canonical "
            "sequence to be chosen -- a tie keeps canonical numbering"
        )


class TestNumberProtein:
    def test_shifted_mutations_move_to_canonical_positions(self):
        cosmic = label(ISOFORM, 26, "V")          # isoform 26 = canonical 20
        result = cn.number_protein("P12345", ISOFORMS, [cosmic, label(ISOFORM, 30)])
        assert result.isoform == "P12345-2"
        assert result.labels[cosmic] == f"{CANONICAL[19]}20V", (
            f"a mutation after the inserted exon should move back by the exon's length, "
            f"got {result.labels[cosmic]}"
        )
        assert result.unmapped == []

    def test_mutations_before_the_difference_keep_their_label(self):
        early = label(ISOFORM, 5)
        result = cn.number_protein("P12345", ISOFORMS, [early, label(ISOFORM, 26), label(ISOFORM, 30)])
        assert result.labels[early] == early

    def test_mutation_in_isoform_only_sequence_is_unmapped(self):
        in_exon = label(ISOFORM, 13)              # inside the inserted WWWWWW exon
        result = cn.number_protein("P12345", ISOFORMS, [in_exon, label(ISOFORM, 26), label(ISOFORM, 30)])
        assert result.unmapped == [in_exon], (
            "a residue that only exists in the isoform has no canonical position -- it "
            "must be reported as unmapped, keeping COSMIC's label"
        )
        assert result.labels[in_exon] == in_exon

    def test_canonical_numbering_leaves_matching_mutations_alone(self):
        muts = [label(CANONICAL, 25), label(CANONICAL, 33)]
        result = cn.number_protein("P12345", ISOFORMS, muts)
        assert result.isoform == ""
        assert result.labels == {m: m for m in muts}
        assert result.unmapped == []

    def test_reference_residue_matching_nowhere_is_unmapped(self, monkeypatch):
        monkeypatch.setattr(cn, "MIN_NUMBERING_FIT", 0.5)   # isolate the per-mutation rule from the protein-level gate
        wrong = "W3A"                              # position 3 is T in every isoform
        result = cn.number_protein("P12345", ISOFORMS, [wrong, label(CANONICAL, 25)])
        assert result.unmapped == [wrong]

    def test_no_canonical_sequence_changes_nothing(self):
        result = cn.number_protein("P99999", {}, ["R5A"])
        assert result.labels == {"R5A": "R5A"} and result.unmapped == [] and result.isoform == ""


class TestPositionMap:
    def test_gap_positions_are_absent(self):
        pmap = cn.position_map(ISOFORM, CANONICAL)
        assert pmap[5] == 5 and pmap[26] == 20
        assert all(p not in pmap for p in range(11, 17)), "the inserted exon has no canonical position"


class TestAmbiguousPlacement:
    # Canonical has a 4-residue repeat "GSGS"; the isoform lacks one unit, so the
    # gap can sit in either unit at the same score and positions after it are
    # unaffected, but residues inside the repeat are placed ambiguously.
    CANON = "MKTAYIAKQR" + "GSGSGSGS" + "NLVPDEHWFC"
    ISO = "MKTAYIAKQR" + "GSGS" + "NLVPDEHWFC"

    def test_gap_in_repeat_is_ambiguous_but_flanks_are_not(self):
        pmap, ambiguous = cn.position_map_with_ambiguity(self.ISO, self.CANON)
        assert ambiguous and ambiguous <= set(range(11, 15))
        assert pmap[5] == 5 and pmap[15] == 19 and not {5, 15} & ambiguous

    def test_unambiguous_alignment_has_no_ambiguous_positions(self):
        _, ambiguous = cn.position_map_with_ambiguity(ISOFORM, CANONICAL)
        assert ambiguous == set()

    def test_mutation_in_ambiguous_region_is_not_moved(self):
        isoforms = {"P1": self.CANON, "P1-2": self.ISO}
        in_repeat = label(self.ISO, 12)             # the S at canonical 12, 14 or 16 -- the alignments disagree
        after = "N15A"                               # canonical 19 -- reliable
        result = cn.number_protein("P1", isoforms, [in_repeat, after, "Y5A", "N15A", "L16A"])
        assert in_repeat in result.ambiguous and in_repeat in result.unmapped
        assert result.labels[in_repeat] == in_repeat
        assert result.labels["N15A"] == "N19A"


class TestPoorFit:
    def test_protein_no_isoform_explains_is_entirely_unmapped(self):
        # 30 mutations fit the isoform, 20 fit nothing: COSMIC numbered on a transcript
        # UniProt doesn't have, so even the fitting ones are unreliable
        good = [label(ISOFORM, p) for p in range(20, 40)]
        junk = [f"{'W' if CANONICAL[p - 1] != 'W' else 'A'}{p}A" for p in range(1, 21)]
        result = cn.number_protein("P12345", ISOFORMS, good + junk)
        assert result.poor_fit and result.isoform == ""
        assert result.unmapped == good + junk and result.labels == {m: m for m in good + junk}

    def test_good_fit_is_not_gated(self):
        result = cn.number_protein("P12345", ISOFORMS, [label(ISOFORM, 26), label(ISOFORM, 30)])
        assert not result.poor_fit

    def test_numbering_fit(self):
        assert cn.numbering_fit(CANONICAL, [label(CANONICAL, 3), "W3A"]) == 0.5
        assert cn.numbering_fit(CANONICAL, ["bogus"]) != cn.numbering_fit(CANONICAL, ["bogus"])  # NaN


class TestFetchIsoformSequences:
    FASTA = (">sp|P12345|TEST_HUMAN Test protein\n" + CANONICAL + "\n"
             ">sp|P12345-2|TEST_HUMAN Isoform 2 of Test protein\n" + ISOFORM + "\n")

    def test_fetches_groups_and_caches(self, tmp_path):
        calls = []

        class Session:
            def get(self, url, params, timeout):
                calls.append(params["query"])
                return FakeResponse(TestFetchIsoformSequences.FASTA)

        cache = tmp_path / "iso.tsv"
        result = cn.fetch_isoform_sequences(["P12345", "O00000"], cache, session=Session())
        assert result["P12345"] == ISOFORMS
        assert result["O00000"] == {}, "an accession UniProt returned nothing for is cached as empty"

        again = cn.fetch_isoform_sequences(["P12345", "O00000"], cache, session=Session())
        assert again == result and len(calls) == 1, "a second run must be served from the cache"

    def test_failed_batch_falls_back_to_single_fetches(self, tmp_path):
        class Session:
            def get(self, url, params, timeout):
                if " OR " in params["query"] or "O00000" in params["query"]:
                    return FakeResponse("", status_code=500)
                return FakeResponse(TestFetchIsoformSequences.FASTA)

        cache = tmp_path / "iso.tsv"
        result = cn.fetch_isoform_sequences(["P12345", "O00000"], cache, session=Session(), backoff=0)
        assert result["P12345"] == ISOFORMS, "a failed batch must be retried one accession at a time"
        assert "O00000" not in cn.load_isoform_cache(cache), (
            "an accession that still fails must NOT be cached, so the next run retries it"
        )


class TestApplyCanonicalNumbering:
    @pytest.fixture
    def mod(self, filter_module, monkeypatch):
        monkeypatch.setattr(filter_module, "fetch_isoform_sequences", lambda *a, **k: {"P12345": ISOFORMS})
        return filter_module

    def test_rewrites_labels_and_records_changes(self, mod):
        moved, early, exon = label(ISOFORM, 26, "V"), label(ISOFORM, 5), label(ISOFORM, 13)
        table = pd.DataFrame({
            "uniprot_id": ["P12345"],
            "mutations_on_protein": [f"{moved} (7); {early} (3); {exon} (2); {label(ISOFORM, 30)} (4)"],
        })
        out = mod.apply_canonical_numbering(table).iloc[0]
        canonical_moved = f"{CANONICAL[19]}20V"
        assert out["mutations_on_protein"].startswith(f"{canonical_moved} (7); {early} (3); {exon} (2)"), (
            f"moved mutations take canonical numbering, patient counts carry over, got "
            f"{out['mutations_on_protein']!r}"
        )
        assert out["cosmic_numbering_isoform"] == "P12345-2"
        assert f"{canonical_moved}={moved}" in out["cosmic_mutation_labels"], (
            "every moved mutation must record COSMIC's original label"
        )
        assert out["unmapped_mutations"] == exon

    def test_missense_position_counts_use_the_hotspots_isoform(self, mod):
        # The hotspots pick isoform -2; the extra singleton must be placed the same way
        hot = [label(ISOFORM, 20), label(ISOFORM, 30), label(ISOFORM, 35)]
        single = label(ISOFORM, 26, "V")  # isoform 26 = canonical 20
        exon = label(ISOFORM, 13)         # inside the extra exon: no canonical position
        table = pd.DataFrame({
            "uniprot_id": ["P12345"],
            "mutations_on_protein": ["; ".join(f"{m} (3)" for m in hot)],
            "missense_on_protein": ["; ".join(f"{m} (3)" for m in hot) + f"; {single} (1); {exon} (2)"],
        })
        out = mod.apply_canonical_numbering(table).iloc[0]
        assert "missense_on_protein" not in out.index
        # canonical 14 (iso 20), 24 (iso 30), 29 (iso 35) and 20 (iso 26, the singleton)
        assert out["missense_position_counts"] == "14:3; 20:1; 24:3; 29:3", (
            "every missense mutation goes on the hotspots' numbering; the exon-only one is dropped"
        )

    def test_missense_counts_sum_per_position(self, mod):
        a, b = label(CANONICAL, 5, "A"), label(CANONICAL, 5, "W")
        table = pd.DataFrame({
            "uniprot_id": ["P12345"],
            "mutations_on_protein": [f"{a} (4)"],
            "missense_on_protein": [f"{a} (4); {b} (2)"],
        })
        assert mod.apply_canonical_numbering(table).iloc[0]["missense_position_counts"] == "5:6"

    def test_without_missense_column_nothing_added(self, mod):
        table = pd.DataFrame({"uniprot_id": ["P12345"], "mutations_on_protein": [f"{label(CANONICAL, 5)} (4)"]})
        assert "missense_position_counts" not in mod.apply_canonical_numbering(table).columns


def test_number_protein_with_fixed_isoform():
    single = label(ISOFORM, 26, "V")  # isoform 26 = canonical 20
    on_canonical = cn.number_protein("P12345", ISOFORMS, [single], isoform="P12345")
    assert on_canonical.labels[single] == single and on_canonical.unmapped == [single], (
        "forced onto canonical numbering, the reference residue doesn't match, so it's unmapped"
    )
    on_isoform = cn.number_protein("P12345", ISOFORMS, [single], isoform="P12345-2")
    assert on_isoform.labels[single] == f"{CANONICAL[19]}20V"
