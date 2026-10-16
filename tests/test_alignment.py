import random

import pytest

from yoda_core.alignment import (
    MSAAligner, SequenceAligner, clean_sequence, detect_type, format_alignment_blocks, parse_fasta,
)

AA = "ACDEFGHIKLMNPQRSTVWY"


def rand_seq(n, seed):
    r = random.Random(seed)
    return ''.join(r.choice(AA) for _ in range(n))


def test_identical_sequences_score_is_blosum_diagonal_sum_and_100_percent_identity():
    s = "MKTAYIAKQR"
    r = SequenceAligner.align_detailed(s, s)
    expected = SequenceAligner.rescore(s, s)
    assert r.aligned1 == s and r.aligned2 == s
    assert r.score == expected and r.identity == 1.0 and r.gaps == 0


@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("mode", ["global", "local"])
def test_reported_score_equals_rescored_alignment(seed, mode):
    """Self-consistency: the traceback must reproduce the DP score."""
    a, b = rand_seq(40 + seed * 5, seed), rand_seq(35 + seed * 3, seed + 100)
    r = SequenceAligner.align_detailed(a, b, mode)
    assert abs(r.score - SequenceAligner.rescore(r.aligned1, r.aligned2)) < 1e-9
    # gapped strings must reproduce the input subsequences
    assert r.aligned1.replace('-', '') in a and r.aligned2.replace('-', '') in b
    if mode == 'global':
        assert r.aligned1.replace('-', '') == a and r.aligned2.replace('-', '') == b


@pytest.mark.parametrize("seed", range(5))
def test_score_is_symmetric_and_global_not_below_trivial_alignment(seed):
    a, b = rand_seq(50, seed), rand_seq(45, seed + 7)
    r1 = SequenceAligner.align_detailed(a, b)
    r2 = SequenceAligner.align_detailed(b, a)
    assert abs(r1.score - r2.score) < 1e-9
    trivial = SequenceAligner.rescore(a, b + '-' * (len(a) - len(b)))   # ungapped a vs b + end gap
    assert r1.score >= trivial - 1e-9


def test_affine_gap_prefers_one_long_gap_to_several_short_ones():
    a = "ACDEFGHIKLMNPQRSTVWY"
    b = a[:8] + "GGGGGG" + a[8:]
    r = SequenceAligner.align_detailed(a, b, 'global', seq_type='protein')
    assert r.aligned1.count('-') == 6 and '------' in r.aligned1


def test_local_alignment_finds_embedded_motif():
    motif = "WYWYHHCCMM"
    a = "AAAAAAAA" + motif + "GGGGGGGG"
    b = "TTTTT" + motif + "SSSSS"
    r = SequenceAligner.align_detailed(a, b, 'local')
    assert motif in r.aligned1 and motif in r.aligned2
    assert (r.end1 - r.start1 + 1) >= len(motif) and r.identity > 0.9


def test_nucleotide_scoring_and_type_detection():
    assert detect_type("ACGTACGTNN") == 'dna' and detect_type("MKTAYIAKQR") == 'protein'
    r = SequenceAligner.align_detailed("ACGTACGT", "ACGTACGT")
    assert r.seq_type == 'dna' and r.score == 40.0


def test_legacy_align_api_returns_four_tuple():
    a1, mid, a2, score = SequenceAligner.align("ACGT", "ACGT", 'global')
    assert (a1, a2) == ("ACGT", "ACGT") and mid == "||||" and score > 0


def test_empty_input_rejected():
    with pytest.raises(ValueError):
        SequenceAligner.align_detailed("", "ACGT")


def test_formatting_has_numbering_and_stats():
    r = SequenceAligner.align_detailed(rand_seq(130, 1), rand_seq(120, 2))
    txt = format_alignment_blocks(r, "A", "B", width=60)
    assert "Identity" in txt and txt.count("\nA ") >= 2


# ---------------------------------------------------------------- FASTA ------
def test_fasta_duplicate_headers_are_uniquified_not_overwritten():
    recs, warns = parse_fasta(">a\nACDE\n>a\nACDF\n>b\nAC")
    assert [n for n, _ in recs] == ['a', 'a_2', 'b']
    assert dict(recs)['a'] == 'ACDE' and dict(recs)['a_2'] == 'ACDF'
    assert any('duplicate' in w for w in warns)


def test_fasta_accepts_headerless_and_cleans_noise():
    recs, warns = parse_fasta("ACDE 12 FG*\n")
    assert recs == [('Sequence_1', 'ACDEFG')]
    assert clean_sequence("1 acg-t\n") == "ACGT"


# ------------------------------------------------------------------ MSA ------
def test_msa_preserves_residues_order_and_equal_length():
    seqs = {"s1": "MKTAYIAKQRQISFVKSHFSRQ", "s2": "MKTAYIAKQRISFVKSHFSRQ",
            "s3": "MKAYIAKQRQISFVKHFSRQ", "s4": "MKTAYIAKQRQISFVKSHFSRQLEE"}
    out = MSAAligner.align(seqs)
    assert list(out) == list(seqs)                          # input order, not guide-tree order
    assert len({len(v) for v in out.values()}) == 1
    for k, v in out.items():
        assert v.replace('-', '') == seqs[k]


def test_msa_aligns_identical_sequences_without_gaps_and_conservation_line():
    seqs = {"a": "ACDEFGHIK", "b": "ACDEFGHIK", "c": "ACDEFGHIK"}
    out = MSAAligner.align(seqs)
    assert all('-' not in v for v in out.values())
    assert set(MSAAligner.conservation_line(out)) == {'*'}


def test_msa_places_gap_where_one_sequence_has_a_deletion():
    seqs = {"a": "MKTAYIAKQRQISFVK", "b": "MKTAYIAKQRQISFVK", "c": "MKTAYIAKQISFVK"}
    out = MSAAligner.align(seqs)
    assert out["c"].count('-') == 2
    assert out["a"].count('-') == 0


def test_msa_is_independent_of_input_order_up_to_permutation():
    base = {"a": rand_seq(60, 1)}
    r = random.Random(5)
    for k in "bcd":
        s = list(base["a"])
        for _ in range(4):
            s[r.randrange(len(s))] = r.choice(AA)
        base[k] = ''.join(s)
    o1 = MSAAligner.align(base)
    rev = dict(reversed(list(base.items())))
    o2 = MSAAligner.align(rev)
    cols1 = sorted(zip(*[o1[k] for k in sorted(o1)]))
    cols2 = sorted(zip(*[o2[k] for k in sorted(o2)]))
    assert cols1 == cols2


def test_msa_rejects_duplicate_names_and_formats_output():
    with pytest.raises(ValueError):
        MSAAligner.align([("x", "ACDE"), ("x", "ACDF")])
    out = MSAAligner.align({"a": "ACDEFG", "b": "ACDFG"})
    assert "CLUSTAL" in MSAAligner.format_clustal(out)
    assert MSAAligner.format_fasta(out).startswith(">a")


def test_dna_msa():
    out = MSAAligner.align({"a": "ACGTACGTAC", "b": "ACGTCGTAC", "c": "ACGTACGTAC"})
    assert all(v.replace('-', '') in ("ACGTACGTAC", "ACGTCGTAC") for v in out.values())
