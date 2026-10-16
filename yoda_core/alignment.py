"""Sequence alignment (pairwise + progressive MSA) -- Qt-free.

* Pairwise: Gotoh algorithm (affine gap penalties) for global (Needleman-Wunsch) and
  local (Smith-Waterman) alignment, BLOSUM62 for proteins and +5/-4 for nucleotides.
* MSA: k-mer distances -> UPGMA guide tree -> progressive profile-profile alignment.

Gap convention (as EMBOSS needle): a gap of length ``k`` costs
``gap_open + (k - 1) * gap_extend``.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from .constants import BLOSUM62

NEG = -1e30
MAX_CELLS = 40_000_000

DNA_ALPHABET = set("ACGTUN")


# ---------------------------------------------------------------------------
# FASTA helpers
# ---------------------------------------------------------------------------
def clean_sequence(raw):
    """Upper-case and drop whitespace, digits, '*' and '-' (GenBank / FASTA noise)."""
    return re.sub(r'[\s\d*\-]', '', raw).upper()


def parse_fasta(text):
    """Parse FASTA text into ``(records, warnings)`` where records is a list of
    ``(name, sequence)`` in input order.

    * Sequences without a header are accepted (named ``Sequence_1`` ...).
    * Duplicate headers are made unique (``name``, ``name_2``, ``name_3`` ...).
    * Characters other than letters are removed and reported.
    """
    records, warnings = [], []
    name, chunks = None, []
    used = {}

    def flush():
        nonlocal name, chunks
        if name is None and not chunks:
            return
        seq_raw = ''.join(chunks)
        seq = clean_sequence(seq_raw)
        bad = re.sub(r'[A-Z]', '', seq)
        if bad:
            warnings.append(f"'{name or 'sequence'}': removed invalid characters {sorted(set(bad))}")
            seq = re.sub(r'[^A-Z]', '', seq)
        nm = name if name is not None else f"Sequence_{len(records) + 1}"
        base = nm
        if base in used:
            used[base] += 1
            nm = f"{base}_{used[base]}"
            warnings.append(f"duplicate header '{base}' renamed to '{nm}'")
        else:
            used[base] = 1
        if seq:
            records.append((nm, seq))
        else:
            warnings.append(f"'{nm}': empty sequence ignored")
        name, chunks = None, []

    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith('>'):
            flush()
            name = s[1:].strip() or None
            if name is None:
                name = f"Sequence_{len(records) + 1}"
        elif s.startswith(';'):
            continue
        else:
            chunks.append(s)
    flush()
    return records, warnings


def detect_type(seq):
    """'dna' if >= 90 % of residues are A/C/G/T/U/N, else 'protein'."""
    s = seq.upper()
    if not s:
        return 'protein'
    frac = sum(1 for c in s if c in DNA_ALPHABET) / len(s)
    return 'dna' if frac >= 0.9 else 'protein'


# ---------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------
def _protein_score(a, b):
    a = a if (a, a) in BLOSUM62 else 'X'
    b = b if (b, b) in BLOSUM62 else 'X'
    return BLOSUM62[(a, b)]


def _dna_score(a, b):
    if a == 'N' or b == 'N':
        return 0
    a = 'T' if a == 'U' else a
    b = 'T' if b == 'U' else b
    return 5 if a == b else -4


def get_scorer(seq_type):
    return _dna_score if seq_type == 'dna' else _protein_score


DEFAULT_GAPS = {'protein': (10.0, 0.5), 'dna': (10.0, 0.5)}


# ---------------------------------------------------------------------------
# Gotoh core
# ---------------------------------------------------------------------------
def _gotoh(n, m, srows, gap_open, gap_extend, local):
    """Affine-gap alignment on a precomputed score matrix.

    ``srows[i][j]`` is the score of aligning item ``i`` with item ``j`` (0-based).
    Returns ``(score, ops, (i_start, j_start), (i_end, j_end))`` where ops is a list
    over alignment columns: ``'M'`` (both), ``'X'`` (item of first, gap in second),
    ``'Y'`` (gap in first, item of second).  Positions are 0-based half-open.
    """
    if n * m > MAX_CELLS:
        raise ValueError(f"Alignment too large ({n} x {m}); limit is {MAX_CELLS} cells.")
    o, e = float(gap_open), float(gap_extend)
    pm = [bytearray(m + 1) for _ in range(n + 1)]
    px = [bytearray(m + 1) for _ in range(n + 1)]
    py = [bytearray(m + 1) for _ in range(n + 1)]

    Mp = [NEG] * (m + 1)
    Xp = [NEG] * (m + 1)
    Yp = [NEG] * (m + 1)
    if not local:
        Mp[0] = 0.0
        for j in range(1, m + 1):
            Yp[j] = -o - (j - 1) * e
            py[0][j] = 0 if j == 1 else 3

    best_score, best_pos = NEG, (0, 0)
    for i in range(1, n + 1):
        Mc = [NEG] * (m + 1)
        Xc = [NEG] * (m + 1)
        Yc = [NEG] * (m + 1)
        if not local:
            Xc[0] = -o - (i - 1) * e
            px[i][0] = 0 if i == 1 else 2
        srow = srows[i - 1]
        pmi, pxi, pyi = pm[i], px[i], py[i]
        for j in range(1, m + 1):
            # --- M: pair (i, j) -------------------------------------------------
            a, b, c = Mp[j - 1], Xp[j - 1], Yp[j - 1]
            if a >= b and a >= c:
                best, ptr = a, 1
            elif b >= c:
                best, ptr = b, 2
            else:
                best, ptr = c, 3
            if local and best <= 0:
                best, ptr = 0.0, 0
            val = best + srow[j - 1]
            if local and val <= 0:
                Mc[j] = NEG
            else:
                Mc[j] = val
                pmi[j] = ptr
                if local and val > best_score:
                    best_score, best_pos = val, (i, j)
            # --- X: item i against a gap (consumes first sequence) ---------------
            a, b, c = Mp[j] - o, Xp[j] - e, Yp[j] - o
            if b >= a and b >= c:
                Xc[j], pxi[j] = b, 2
            elif a >= c:
                Xc[j], pxi[j] = a, 1
            else:
                Xc[j], pxi[j] = c, 3
            # --- Y: item j against a gap (consumes second sequence) --------------
            a, b, c = Mc[j - 1] - o, Yc[j - 1] - e, Xc[j - 1] - o
            if b >= a and b >= c:
                Yc[j], pyi[j] = b, 3
            elif a >= c:
                Yc[j], pyi[j] = a, 1
            else:
                Yc[j], pyi[j] = c, 2
        Mp, Xp, Yp = Mc, Xc, Yc

    ops = []
    if local:
        if best_score <= 0:
            return 0.0, [], (0, 0), (0, 0)
        i, j = best_pos
        state = 1
        score = best_score
        end = (i, j)
        while True:
            if state == 1:
                ops.append('M')
                ptr = pm[i][j]
                i -= 1
                j -= 1
                if ptr == 0:
                    break
                state = ptr
            elif state == 2:
                ops.append('X')
                state = px[i][j]
                i -= 1
            else:
                ops.append('Y')
                state = py[i][j]
                j -= 1
        ops.reverse()
        return score, ops, (i, j), end

    finals = [(Mp[m], 1), (Xp[m], 2), (Yp[m], 3)]
    score, state = max(finals, key=lambda t: t[0])
    i, j = n, m
    while i > 0 or j > 0:
        if state == 1:
            ops.append('M')
            state = pm[i][j]
            i -= 1
            j -= 1
        elif state == 2:
            ops.append('X')
            state = px[i][j]
            i -= 1
        else:
            ops.append('Y')
            state = py[i][j]
            j -= 1
    ops.reverse()
    return score, ops, (0, 0), (n, m)


# ---------------------------------------------------------------------------
# Pairwise aligner
# ---------------------------------------------------------------------------
@dataclass
class AlignmentResult:
    aligned1: str
    aligned2: str
    midline: str
    score: float
    identity: float            # fraction of alignment columns
    similarity: float
    gaps: int
    length: int
    start1: int                # 1-based inclusive
    end1: int
    start2: int
    end2: int
    seq_type: str
    mode: str
    gap_open: float
    gap_extend: float
    warnings: list = field(default_factory=list)

    def stats_line(self):
        return (f"Length: {self.length}  Identity: {self.identity * 100:.1f}%  "
                f"Similarity: {self.similarity * 100:.1f}%  Gaps: {self.gaps}")


class SequenceAligner:
    @staticmethod
    def align_detailed(seq1, seq2, mode='global', seq_type=None, gap_open=None, gap_extend=None):
        seq1, seq2 = clean_sequence(seq1), clean_sequence(seq2)
        if not seq1 or not seq2:
            raise ValueError("Both sequences must be non-empty.")
        if mode not in ('global', 'local'):
            raise ValueError("mode must be 'global' or 'local'")
        if seq_type is None:
            seq_type = 'dna' if (detect_type(seq1) == 'dna' and detect_type(seq2) == 'dna') else 'protein'
        scorer = get_scorer(seq_type)
        go, ge = DEFAULT_GAPS[seq_type]
        go = go if gap_open is None else gap_open
        ge = ge if gap_extend is None else gap_extend

        cache = {}
        srows = []
        for a in seq1:
            row = cache.get(a)
            if row is None:
                row = [scorer(a, b) for b in seq2]
                cache[a] = row
            srows.append(row)

        score, ops, (i0, j0), (i1, j1) = _gotoh(len(seq1), len(seq2), srows, go, ge, mode == 'local')
        a1, a2 = [], []
        i, j = i0, j0
        for op in ops:
            if op == 'M':
                a1.append(seq1[i])
                a2.append(seq2[j])
                i += 1
                j += 1
            elif op == 'X':
                a1.append(seq1[i])
                a2.append('-')
                i += 1
            else:
                a1.append('-')
                a2.append(seq2[j])
                j += 1
        s1, s2 = ''.join(a1), ''.join(a2)
        mid, ident, sim, gaps = [], 0, 0, 0
        for x, y in zip(s1, s2):
            if x == '-' or y == '-':
                mid.append(' ')
                gaps += 1
            elif x == y:
                mid.append('|')
                ident += 1
                sim += 1
            elif scorer(x, y) > 0 and seq_type == 'protein':
                mid.append(':')
                sim += 1
            else:
                mid.append('.')
        L = max(1, len(s1))
        return AlignmentResult(
            aligned1=s1, aligned2=s2, midline=''.join(mid), score=score,
            identity=ident / L, similarity=sim / L, gaps=gaps, length=len(s1),
            start1=i0 + 1, end1=i1, start2=j0 + 1, end2=j1,
            seq_type=seq_type, mode=mode, gap_open=go, gap_extend=ge,
        )

    @staticmethod
    def align(seq1, seq2, mode='global', **kw):
        """Backwards compatible API: ``(aligned1, connections, aligned2, score)``."""
        r = SequenceAligner.align_detailed(seq1, seq2, mode, **kw)
        return r.aligned1, r.midline, r.aligned2, r.score

    @staticmethod
    def rescore(aligned1, aligned2, seq_type='protein', gap_open=None, gap_extend=None):
        """Re-compute the score of an existing alignment (used for self-checks/tests)."""
        scorer = get_scorer(seq_type)
        go, ge = DEFAULT_GAPS[seq_type]
        go = go if gap_open is None else gap_open
        ge = ge if gap_extend is None else gap_extend
        total, in_x, in_y = 0.0, False, False
        for x, y in zip(aligned1, aligned2):
            if x == '-':
                total -= ge if in_y else go
                in_y, in_x = True, False
            elif y == '-':
                total -= ge if in_x else go
                in_x, in_y = True, False
            else:
                total += scorer(x, y)
                in_x = in_y = False
        return total


def format_alignment_blocks(res, name1="A", name2="B", width=60):
    """Human readable, wrapped alignment (EMBOSS-like blocks with residue numbering)."""
    w = max(len(name1), len(name2), 4)
    lines = [res.stats_line(), f"Score: {res.score:.1f}  ({res.mode}, {res.seq_type})", ""]
    p1, p2 = res.start1 - 1, res.start2 - 1
    for k in range(0, res.length, width):
        s1, s2, mid = res.aligned1[k:k + width], res.aligned2[k:k + width], res.midline[k:k + width]
        n1 = p1 + 1
        n2 = p2 + 1
        p1 += sum(1 for c in s1 if c != '-')
        p2 += sum(1 for c in s2 if c != '-')
        lines.append(f"{name1:<{w}} {n1:>6} {s1} {p1}")
        lines.append(f"{'':<{w}} {'':>6} {mid}")
        lines.append(f"{name2:<{w}} {n2:>6} {s2} {p2}")
        lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Multiple sequence alignment
# ---------------------------------------------------------------------------
def _kmer_counts(seq, k):
    d = {}
    for i in range(len(seq) - k + 1):
        km = seq[i:i + k]
        d[km] = d.get(km, 0) + 1
    return d


def _kmer_distance(a, b, k):
    ca, cb = _kmer_counts(a, k), _kmer_counts(b, k)
    shared = sum(min(v, cb.get(km, 0)) for km, v in ca.items())
    denom = max(1, min(len(a), len(b)) - k + 1)
    return max(0.0, 1.0 - shared / denom)


def _upgma(dist):
    """UPGMA on a symmetric distance matrix. Returns a nested tuple tree of indices."""
    n = len(dist)
    nodes = {i: (i, 1) for i in range(n)}            # id -> (tree, size)
    d = {(i, j): dist[i][j] for i in range(n) for j in range(i + 1, n)}
    next_id = n
    while len(nodes) > 1:
        (a, b), _ = min(d.items(), key=lambda kv: (kv[1], kv[0]))
        ta, sa = nodes.pop(a)
        tb, sb = nodes.pop(b)
        new = next_id
        next_id += 1
        for c in list(nodes):
            dac = d.get((min(a, c), max(a, c)))
            dbc = d.get((min(b, c), max(b, c)))
            d[(min(new, c), max(new, c))] = (dac * sa + dbc * sb) / (sa + sb)
        d = {k: v for k, v in d.items() if a not in k and b not in k}
        nodes[new] = ((ta, tb), sa + sb)
    return next(iter(nodes.values()))[0]


def _profile_columns(rows):
    """Per-column residue frequencies of a profile (list of equal-length strings)."""
    n = len(rows)
    cols = []
    for c in range(len(rows[0])):
        cnt = {}
        for r in rows:
            ch = r[c]
            if ch != '-':
                cnt[ch] = cnt.get(ch, 0) + 1
        cols.append({k: v / n for k, v in cnt.items()})
    return cols


def _align_profiles(rows_a, rows_b, scorer, gap_open, gap_extend):
    cols_a, cols_b = _profile_columns(rows_a), _profile_columns(rows_b)
    memo = {}
    srows = []
    for ca in cols_a:
        row = []
        for cb in cols_b:
            key = (tuple(sorted(ca.items())), tuple(sorted(cb.items())))
            v = memo.get(key)
            if v is None:
                v = sum(fa * fb * scorer(x, y) for x, fa in ca.items() for y, fb in cb.items())
                memo[key] = v
            row.append(v)
        srows.append(row)
    _, ops, _, _ = _gotoh(len(cols_a), len(cols_b), srows, gap_open, gap_extend, False)
    new_a = [[] for _ in rows_a]
    new_b = [[] for _ in rows_b]
    i = j = 0
    for op in ops:
        if op == 'M':
            for k, r in enumerate(rows_a):
                new_a[k].append(r[i])
            for k, r in enumerate(rows_b):
                new_b[k].append(r[j])
            i += 1
            j += 1
        elif op == 'X':
            for k, r in enumerate(rows_a):
                new_a[k].append(r[i])
            for k in range(len(rows_b)):
                new_b[k].append('-')
            i += 1
        else:
            for k in range(len(rows_a)):
                new_a[k].append('-')
            for k, r in enumerate(rows_b):
                new_b[k].append(r[j])
            j += 1
    return [''.join(r) for r in new_a], [''.join(r) for r in new_b]


class MSAAligner:
    @staticmethod
    def align(sequences, seq_type=None, gap_open=None, gap_extend=None):
        """Progressive multiple alignment.

        ``sequences``: dict ``name -> sequence`` or list of ``(name, sequence)``.
        Returns an ordered dict ``name -> aligned sequence`` (input order preserved,
        independent of the guide tree).
        """
        items = list(sequences.items()) if isinstance(sequences, dict) else list(sequences)
        names = [n for n, _ in items]
        seqs = [clean_sequence(s) for _, s in items]
        if len(set(names)) != len(names):
            raise ValueError("Sequence names must be unique (use parse_fasta to uniquify).")
        if any(not s for s in seqs):
            raise ValueError("Empty sequence in MSA input.")
        if len(seqs) == 1:
            return {names[0]: seqs[0]}
        if seq_type is None:
            seq_type = 'dna' if all(detect_type(s) == 'dna' for s in seqs) else 'protein'
        scorer = get_scorer(seq_type)
        go, ge = DEFAULT_GAPS[seq_type]
        go = go if gap_open is None else gap_open
        ge = ge if gap_extend is None else gap_extend

        k = 4 if seq_type == 'dna' else 2
        n = len(seqs)
        dist = [[0.0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if min(len(seqs[i]), len(seqs[j])) < k + 1:
                    r = SequenceAligner.align_detailed(seqs[i], seqs[j], 'global', seq_type=seq_type)
                    d = 1.0 - r.identity
                else:
                    d = _kmer_distance(seqs[i], seqs[j], k)
                dist[i][j] = dist[j][i] = d
        tree = _upgma(dist)

        def build(node):
            if isinstance(node, int):
                return [node], [seqs[node]]
            ia, ra = build(node[0])
            ib, rb = build(node[1])
            na, nb = _align_profiles(ra, rb, scorer, go, ge)
            return ia + ib, na + nb

        idx, rows = build(tree)
        by_index = dict(zip(idx, rows))
        return {names[i]: by_index[i] for i in range(n)}

    # -- annotation -----------------------------------------------------------
    @staticmethod
    def conservation_line(aligned, seq_type=None):
        """Clustal style line: ``*`` identical, ``:`` all pairs BLOSUM62 >= 1,
        ``.`` all pairs >= 0, blank otherwise (protein only)."""
        rows = list(aligned.values())
        if not rows:
            return ""
        if seq_type is None:
            seq_type = 'dna' if all(detect_type(r.replace('-', '')) == 'dna' for r in rows) else 'protein'
        out = []
        for c in range(len(rows[0])):
            col = [r[c] for r in rows]
            if '-' in col:
                out.append(' ')
            elif len(set(col)) == 1:
                out.append('*')
            elif seq_type == 'protein':
                scores = [_protein_score(a, b) for ai, a in enumerate(col) for b in col[ai + 1:]]
                out.append(':' if min(scores) >= 1 else ('.' if min(scores) >= 0 else ' '))
            else:
                out.append(' ')
        return ''.join(out)

    @staticmethod
    def format_clustal(aligned, width=60):
        if not aligned:
            return ""
        rows = list(aligned.items())
        w = min(24, max(len(n) for n, _ in rows) + 1)
        cons = MSAAligner.conservation_line(aligned)
        length = len(rows[0][1])
        out = ["CLUSTAL multiple sequence alignment (Yoda Studio)", ""]
        for k in range(0, length, width):
            for n, s in rows:
                out.append(f"{n[:w - 1]:<{w}}{s[k:k + width]}")
            out.append(f"{'':<{w}}{cons[k:k + width]}")
            out.append("")
        return "\n".join(out)

    @staticmethod
    def format_fasta(aligned, width=60):
        out = []
        for n, s in aligned.items():
            out.append(f">{n}")
            out.extend(s[k:k + width] for k in range(0, len(s), width))
        return "\n".join(out) + "\n"
