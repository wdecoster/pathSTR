"""
Split repeat sequences into tandem runs, each with its own period.

A fixed k-mer size does not fit loci that mix motifs of different lengths, such as
GOLGA8A with (TTTC)n, (CT)n and (CCCTCT)n stretches, or CNBP with (CAGG)n and (CA)n:
k-mers of the shortest motif cut the longer motifs into overlapping pieces. Here every
run gets the period that explains it, preferring the shortest one (so a CT dimer stays a
dimer), and is labelled with its repeat unit.
"""

from collections import Counter
from functools import lru_cache

import numpy as np

# periods (bp) considered for tandem runs
PERIODS = tuple(range(1, 9))
# a run needs at least this many copies of its unit...
MIN_COPIES = 2
# ...or this many for units longer than 6 bp, which otherwise pick up chance repeats
MIN_COPIES_LONG = 3
# ...and has to span at least this many bases (no (C)2 blocks)
MIN_SPAN = 4
# units that are not catalog motifs need more: otherwise a single interruption in a
# catalog-motif array, such as AAGGG AAGG AAGGG in RFC1, becomes a 2-copy (AAGG)2 run
MIN_COPIES_OTHER = 3
MIN_SPAN_OTHER = 8
# catalog motifs and units common at the locus may be as short as (T)3
MIN_SPAN_KNOWN = 3
# cost of starting a run, relative to 1 per base outside any run: discourages fragmentation
RUN_PENALTY = 0.5


def canonical(unit):
    """
    The lexicographically smallest rotation of a unit, so that all phases of a run get one label

    >>> canonical("TCTC"), canonical("CAGG")
    ('CTCT', 'AGGC')
    """
    return min(unit[i:] + unit[:i] for i in range(len(unit)))


def primitive(unit):
    """
    The shortest unit that tiles this unit

    >>> primitive("CTCT"), primitive("CCTT")
    ('CT', 'CCTT')
    """
    n = len(unit)
    for p in range(1, n):
        if n % p == 0 and unit[:p] * (n // p) == unit:
            return unit[:p]
    return unit


def motif_spelling(motifs):
    """
    Map the canonical rotation of each catalog motif to the catalog's spelling,
    so runs are labelled as the catalog writes them (CAGG rather than AGGC)

    >>> motif_spelling(["CAGG", "CA"])
    {'AGGC': 'CAGG', 'AC': 'CA'}
    """
    return {canonical(primitive(m.upper())): m.upper() for m in motifs if "N" not in m.upper()}


def _run_lengths(a, p):
    """For every position i, the length of the stretch from i on where s[j] == s[j + p]"""
    same = a[p:] == a[:-p]
    idx = np.arange(len(same))
    next_mismatch = np.minimum.accumulate(np.where(~same, idx, len(same))[::-1])[::-1]
    return np.append(next_mismatch - idx, 0)


@lru_cache(maxsize=100_000)
def unit_of(stretch):
    """The label of a run starting with this stretch of one period: canonical primitive unit"""
    return canonical(primitive(stretch))


@lru_cache(maxsize=200_000)
def segment(seq, preferred=frozenset(), common=frozenset()):
    """
    Split a sequence into tandem runs, by dynamic programming over its positions: a base is
    either outside any run (cost 1), or starts a run of whole copies of a unit of period p
    (cost RUN_PENALTY, plus a tiny term that prefers the shortest period).
    Returns a tuple of (unit, start, end), with unit None for bases outside any run.
    Units are canonical rotations; see motif_spelling for the catalog's spelling.
    When preferred (canonical catalog motifs) is given, other units need MIN_COPIES_OTHER
    copies, and also MIN_SPAN_OTHER bases unless they are in common (units frequent at the
    locus, see locus_units).

    >>> segment("CTTTCTTTCTTTCTCTCTCTCTCT")
    (('CTTT', 0, 12), ('CT', 12, 24))
    >>> segment("GACAGCAGCAGCAGT")
    ((None, 0, 2), ('AGC', 2, 14), (None, 14, 15))

    With catalog motifs, a single interruption does not become a run of its own:

    >>> segment("AAGGGAAGGGAAGGGAAGGAAGGGAAGGGAAGGG")
    (('AAGGG', 0, 15), ('AAGG', 15, 23), ('AAGGG', 23, 33), (None, 33, 34))
    >>> segment("AAGGGAAGGGAAGGGAAGGAAGGGAAGGGAAGGG", frozenset({"AAGGG"}))
    (('AAGGG', 0, 15), (None, 15, 17), ('AAGGG', 17, 32), (None, 32, 34))
    """
    s = seq.upper()
    n = len(s)
    a = np.frombuffer(s.encode(), dtype=np.uint8)
    strict = bool(preferred)
    runs = {p: _run_lengths(a, p).tolist() for p in PERIODS if n >= 2 * p}
    cost = [0.0] * (n + 1)
    choice = [None] * (n + 1)
    for i in range(n - 1, -1, -1):
        cost[i] = cost[i + 1] + 1
        choice[i] = (None, i + 1)
        for p, r in runs.items():
            copies = (r[i] + p) // p if i < len(r) - 1 else 0
            min_copies = MIN_COPIES if p <= 6 else MIN_COPIES_LONG
            if copies < min_copies:
                continue
            min_span = MIN_SPAN
            if strict:
                unit = unit_of(s[i : i + p])
                min_span = MIN_SPAN_KNOWN
            if strict and unit not in preferred:
                min_copies = max(min_copies, MIN_COPIES_OTHER)
                if unit not in common:
                    min_span = MIN_SPAN_OTHER
                if copies < min_copies:
                    continue
            # end after all copies, or one copy earlier, which lets a neighbouring run take over
            for c in {copies, max(copies - 1, min_copies)}:
                if c * p < min_span:
                    continue
                candidate = cost[i + c * p] + RUN_PENALTY + 0.001 * p
                # on a tie, start the run: leaves gaps at interruptions rather than at the start
                if candidate <= cost[i]:
                    cost[i] = candidate
                    choice[i] = (p, i + c * p)
    out = []
    i = 0
    while i < n:
        p, end = choice[i]
        unit = None if p is None else unit_of(s[i : i + p])
        if out and out[-1][0] == unit and out[-1][2] == i:
            out[-1] = (unit, out[-1][1], end)
        else:
            out.append((unit, i, end))
        i = end
    return tuple(out)


def locus_units(seqs, spelling=None, min_fraction=0.01):
    """
    The units, other than catalog motifs, that are common at a locus: covering at least
    min_fraction of the bases of its alleles when segmented with the strict rules for
    non-catalog units. Segmenting again with these as common units also labels their short
    runs (e.g. (T)5 in GOLGA8A), while rare units, typically 2-copy runs at interruptions,
    stay strict. Returns canonical units.

    >>> sorted(locus_units(["CAGCAGCAGCAGTTTTTTTTTT", "CAGCAGTTTTT"], motif_spelling(["CAG"])))
    ['T']
    """
    preferred = frozenset(spelling or {})
    coverage = Counter()
    for seq in seqs:
        for unit, start, end in segment(seq, preferred):
            coverage[unit] += end - start
    total = sum(coverage.values()) or 1
    return frozenset(
        u
        for u, n in coverage.items()
        if u is not None and u not in preferred and n / total >= min_fraction
    )


def base_labels(seq, spelling=None, common=frozenset()):
    """
    One label per base of the sequence: the unit of the run it is in (in the catalog's
    spelling if known), or None outside any run

    >>> base_labels("CAGGCAGGCAGGTT", motif_spelling(["CAGG"]))
    ['CAGG', 'CAGG', 'CAGG', 'CAGG', 'CAGG', 'CAGG', 'CAGG', 'CAGG', 'CAGG', 'CAGG', 'CAGG', 'CAGG', None, None]
    """
    spelling = spelling or {}
    labels = []
    for unit, start, end in segment(seq, frozenset(spelling), common):
        labels.extend([spelling.get(unit, unit) if unit else None] * (end - start))
    return labels


def hover_labels(seq, spelling=None, common=frozenset(), max_gap=12):
    """
    Like base_labels, but bases outside any run get the sequence of the whole stretch
    outside runs (lowercase, shortened to max_gap bases), so interruptions can be read

    >>> hover_labels("CAGCAGCAGCTTTCAGCAGCAG", motif_spelling(["CAG"]))[8:14]
    ['CAG', 'cttt', 'cttt', 'cttt', 'cttt', 'CAG']
    """
    spelling = spelling or {}
    labels = []
    for unit, start, end in segment(seq, frozenset(spelling), common):
        if unit:
            label = spelling.get(unit, unit)
        else:
            gap = seq[start:end].lower()
            label = gap if len(gap) <= max_gap else gap[:max_gap] + "…"
        labels.extend([label] * (end - start))
    return labels
