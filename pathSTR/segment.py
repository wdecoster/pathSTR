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


def mixed_periods(motifs):
    """
    Whether a locus has catalog motifs (of 2-8 bp) where the length of one divides that of
    another, so k-mers of the shortest motif cut the longer ones into overlapping pieces.
    Only such loci are plotted by runs; the others keep the k-mer plot.

    >>> mixed_periods(["CT", "TTTC", "CCTT", "CCCTCT"]), mixed_periods(["CAGG", "CAGA", "CA"])
    (True, True)
    >>> mixed_periods(["AAGGG", "AAAGGG"]), mixed_periods(["A", "GAA"]), mixed_periods(["NGC", "GCN"])
    (False, False, False)
    """
    lengths = sorted({len(m) for m in motifs if "N" not in m.upper() and 2 <= len(m) <= max(PERIODS)})
    return any(b % a == 0 for i, a in enumerate(lengths) for b in lengths[i + 1 :])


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

    A run may end with a partial copy:

    >>> segment("TTTCTTTCTTTCTT", frozenset({"CTTT"}))
    (('CTTT', 0, 14),)
    >>> segment("GACAGCAGCAGCAGT")
    ((None, 0, 2), ('AGC', 2, 14), (None, 14, 15))

    An interruption is left outside the runs, and does not become a run of its own:

    >>> segment("AAGGGAAGGGAAGGGAAGGTTAAGGGAAGGGAAGGG", frozenset({"AAGGG"}))
    (('AAGGG', 0, 19), (None, 19, 21), ('AAGGG', 21, 36))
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
            # end after all copies, or one copy earlier, which lets a neighbouring run take over,
            # or after a partial last copy (TTTC TTTC TT), as far as the sequence follows the unit
            # (a hair more costly, so it does not take bases from a neighbouring run on a tie)
            ends = {
                i + c * p: 0.0 for c in {copies, max(copies - 1, min_copies)} if c * p >= min_span
            }
            partial_end = min(i + r[i] + p, n)
            if copies * p >= min_span and partial_end not in ends:
                ends[partial_end] = 0.0001
            for end, extra in ends.items():
                candidate = cost[end] + RUN_PENALTY + 0.001 * p + extra
                # on a tie, start the run: leaves gaps at interruptions rather than at the start
                if candidate <= cost[i]:
                    cost[i] = candidate
                    choice[i] = (p, end)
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


def fits(stretch, unit):
    """
    Whether a stretch could be (part of) a run of the unit, in any phase

    >>> fits("TT", "CTTT"), fits("C", "CTTT"), fits("ACA", "AGC")
    (True, True, False)
    """
    return stretch.upper() in unit * (len(stretch) // len(unit) + 2)


def fill_gaps(seq, segments, known=frozenset(), single=()):
    """
    Second pass over the segments: bases outside any run that continue the run before or
    after them in phase join that run (e.g. the C in TTTC TTTC C TTTC, which continues the
    next run); a stretch of at least two copies of a known unit (catalog or common at the
    locus) gets that unit, such as TT with the T monomer. What fits neither, like the CAA
    interruption in HTT (CAG CAG CA|A CAG: a G is expected), stays outside the runs.
    Last, a single exact copy of a motif in single (catalog motifs of at least 3 bp, as the
    catalog spells them) gets that motif: A CAGG CAGC between CAGG runs in CNBP leaves only
    A and the CAGC interruption outside.

    >>> fill_gaps("CAGGCAGGACAGGCAGCCAGGCAGG", segment("CAGGCAGGACAGGCAGCCAGGCAGG", frozenset({"AGGC"})), {"AGGC"}, ("CAGG",))
    (('AGGC', 0, 8), (None, 8, 9), ('AGGC', 9, 13), (None, 13, 17), ('AGGC', 17, 25))
    >>> fill_gaps("TTTCTTTCTTTCCTTTCTTTCTTTGTT", segment("TTTCTTTCTTTCCTTTCTTTCTTTGTT"), {"T"})
    (('CTTT', 0, 24), (None, 24, 25), ('T', 25, 27))
    >>> fill_gaps("CAGCAGCAACAGCAG", segment("CAGCAGCAACAGCAG", frozenset({"AGC"})), {"AGC"})
    (('AGC', 0, 8), (None, 8, 9), ('AGC', 9, 15))
    """
    s = seq.upper()
    known = sorted(known, key=lambda u: (len(u), u))
    out = []
    for k, (unit, start, end) in enumerate(segments):
        if unit is not None:
            out.append((unit, start, end))
            continue
        head_unit = head = 0
        if k > 0 and segments[k - 1][0]:
            head_unit, prev_start = segments[k - 1][0], segments[k - 1][1]
            p = len(head_unit)
            while (
                start + head < end
                and start + head - p >= prev_start
                and s[start + head] == s[start + head - p]
            ):
                head += 1
        tail_unit = tail = 0
        if k + 1 < len(segments) and segments[k + 1][0]:
            tail_unit, next_end = segments[k + 1][0], segments[k + 1][2]
            p = len(tail_unit)
            while (
                end - tail - 1 >= start + head
                and end - tail - 1 + p < next_end
                and s[end - tail - 1] == s[end - tail - 1 + p]
            ):
                tail += 1
        if head:
            out.append((head_unit, start, start + head))
        out.extend(_fill_known(s, start + head, end - tail, known, single))
        if tail:
            out.append((tail_unit, end - tail, end))
    merged = []
    for unit, start, end in out:
        if merged and merged[-1][0] == unit:
            merged[-1] = (unit, merged[-1][1], end)
        else:
            merged.append((unit, start, end))
    return tuple(merged)


def _fill_known(s, start, end, known, single=()):
    """
    Label s[start:end] with a known unit it is at least two copies of; else its longest
    start, and then its longest end, that are; in what is left, single copies of the motifs
    in single; the rest stays outside the runs (None)
    """
    if start >= end:
        return []

    def known_fit(stretch):
        return next((u for u in known if len(stretch) >= 2 * len(u) and fits(stretch, u)), None)

    if unit := known_fit(s[start:end]):
        return [(unit, start, end)]
    for h in range(end - start - 1, 1, -1):
        if unit := known_fit(s[start : start + h]):
            return [(unit, start, start + h)] + _fill_known(s, start + h, end, known, single)
    for t in range(end - start - 1, 1, -1):
        if unit := known_fit(s[end - t : end]):
            return _single_copies(s, start, end - t, single) + [(unit, end - t, end)]
    return _single_copies(s, start, end, single)


def _single_copies(s, start, end, single):
    """Label the leftmost exact copies of motifs in single within s[start:end], else None"""
    out = []
    i = start
    while i < end:
        motif = next((m for m in single if s.startswith(m, i) and i + len(m) <= end), None)
        if motif:
            out.append((unit_of(motif), i, i + len(motif)))
            i += len(motif)
        else:
            out.append((None, i, i + 1))
            i += 1
    return out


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
    preferred = frozenset(spelling)
    single = tuple(m for m in spelling.values() if len(m) >= 3)
    segments = fill_gaps(seq, segment(seq, preferred, common), preferred | common, single)
    for unit, start, end in segments:
        labels.extend([spelling.get(unit, unit) if unit else None] * (end - start))
    return labels


def hover_labels(seq, spelling=None, common=frozenset(), max_gap=12):
    """
    Like base_labels, but bases outside any run get the sequence of the whole stretch
    outside runs (lowercase, shortened to max_gap bases), so interruptions can be read

    >>> hover_labels("CAGCAGCAGTTTTCAGCAGCAG", motif_spelling(["CAG"]))[8:14]
    ['CAG', 'tttt', 'tttt', 'tttt', 'tttt', 'CAG']
    """
    spelling = spelling or {}
    labels = []
    preferred = frozenset(spelling)
    single = tuple(m for m in spelling.values() if len(m) >= 3)
    segments = fill_gaps(seq, segment(seq, preferred, common), preferred | common, single)
    for unit, start, end in segments:
        if unit:
            label = spelling.get(unit, unit)
        else:
            gap = seq[start:end].lower()
            label = gap if len(gap) <= max_gap else gap[:max_gap] + "…"
        labels.extend([label] * (end - start))
    return labels
