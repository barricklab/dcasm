#!/usr/bin/env python3
"""Find tandem repeats in dcasm's references that are simple to collapse: two or more head-to-tail
copies of a unit of at least --min-unit bp (default 250), exact, or for units of at least
--near-unit bp (default 2000) at least --min-identity (default 97%) identical, whose unit occurs
nowhere else in the genome. One row per repeat, for planning simulations: collapsing a repeat to
one copy in a simulated reference and mapping the pair's real reads to it should show a
duplication (or amplification) that software ought to detect.

  bin/tandem_repeats.py --all -o tandem_repeats.csv
  bin/tandem_repeats.py --all --all-repeats -o all_tandem_repeats.csv   # every repeat, every column
  bin/tandem_repeats.py GCA_057812215.1 GCA_022591895.1

A tandem repeat with period d is a maximal stretch [a, a+L+d) where s[x] == s[x+d] for every x in
[a, a+L) (A, C, G and T only; any other base never matches), with L >= d, so it holds at least two
full copies of its d-bp unit, plus partial_bases of a further copy. Exact runs of one array that
a differing base splits (runs on the same record that touch, overlap or are less than a unit
apart, with one unit length within 2% of a whole multiple of the other and the units sharing at
least half of their 31-mers) are merged
into one row: exact_pieces says how many runs it joins (1: the whole array is exact), copies and
partial_bases count the whole array in units of the longest run's unit, and collapse removes all
but one copy of it, so the copy left may carry either version of a differing base. The whole repeat (all of its
copies) must be less than --max-fraction (default 0.2) of the record it is on, so that collapsing it
leaves most of the chromosome or plasmid in place. Only primitive units are
reported (a unit that is itself repeated, such as a 210-bp stretch of a 30-bp VNTR, is not), so
short-period arrays and homopolymers never appear. Circular records are scanned across their
origin. Every reference an ok test uses is scanned (a test's own reference too), and each row
names the reference and the datasets that use it.

Near-identical copies: for units of at least --near-unit bp, exact matches between the copies
(31-mers at offset d) are chained across differences: at most 300 bp apart, at offsets within
50 bp of each other (indels). A chain that covers a whole unit, so that the copies abut, is a
tandem duplication; differences is the edit distance between neighbouring copies (aligned base
by base between the exact matches, plus any bases between the copies; summed over the copies),
identity is 1 - differences / the compared length, and duplications under --min-identity, or that
are an exact repeat, or a multiple of a period found in the same stretch, are left out. Their
collapse deletes all but the last copy, cut at matching points so the copy left is whole, so the
simulated reads from the deleted copies also differ from it at those sites.

Columns (the default, simple repeats only): accession, seq_id, topology, record_length, start, end
(1-based, the whole repeat; end < start when it crosses the origin of a circular record),
unit_length, copies, partial_bases, region_length, fraction_of_record (region_length /
record_length), unit_gc, identity (1 for an exact repeat), differences, partial_copies_elsewhere,
elsewhere, features (overlapping CDS/rRNA/tRNA/mobile_element), collapse (a GenomeDiff DEL that
leaves one copy, for gdtools APPLY), reference, datasets (<test_reads>:<sra_run>), organism.
--all-repeats writes every repeat found, with exact_pieces, flanking_inexact_bp,
unit_kmers_elsewhere, full_copies_elsewhere and simple too.

Copies elsewhere: a repeat whose unit also occurs outside the tandem (one of several rRNA operons,
an IS element) is harder to call, since its reads are shared with the other copies. Each unit's
31-mers (both strands, independent of where the unit is cut) are looked up in the rest of the
genome, every record, outside the tandem itself, and the places they fall are grouped into loci
(gaps under 1 kb). A locus that touches the tandem (within 1 kb) is more of the same array whose
copies are not exact: flanking_inexact_bp is its length, so the array's real extent is larger and
its copy number ambiguous. The other loci are copies elsewhere in the genome: unit_kmers_elsewhere is
the fraction of the unit's 31-mers found in them, full_copies_elsewhere counts loci with >= 90% of
them, partial_copies_elsewhere those with 10-90%, and elsewhere lists the three largest as
seq_id:start-end(percent).

A repeat is simple, the easiest case to simulate and call, when it is one exact array
(exact_pieces 1) or a near-identical duplication, has no inexact copies beside it, and has no full
copy of its unit anywhere else in the genome (and, if its copies are near-identical, does not
overlap a repeat of an unrelated period); nor a partial copy, unless the unit is longer than
--simple-partial-ok bp (default 2000) and each partial copy holds less than 75% of the unit's
31-mers: there a partial copy is usually an IS element or a gene shared with a paralog inside the
duplicated stretch, while one of several rRNA operons shares nearly all of its unit.

Method: exact 31-mers (2-bit codes, numpy) are sorted; each occurrence is paired with its next
few occurrences, giving seeds (j, d) with min_unit <= d <= n/2; the seeds of each diagonal are
merged and extended base by base to the maximal stretch where s[x] == s[x+d].
"""

import argparse
import csv
import gzip
import os
import re
import sys
from multiprocessing import Pool

try:
    import numpy as np
except ImportError:
    sys.exit("tandem_repeats.py needs numpy: run it in the dcasm environment (conda activate ./env)")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layout  # noqa: E402
from make_reference import csv_rows, test_runs  # noqa: E402

K = 31
PAIR_DEPTH = 4            # pair each k-mer occurrence with its next few occurrences
CIRCULAR_PAD = 500_000    # bases of a circular record added at each end, to see across the origin
FEATURE_TYPES = {"CDS", "rRNA", "tRNA", "mobile_element"}
MAX_FEATURES = 6
MERGE_UNIT_DIFF = 0.02    # exact runs of one array: unit lengths within 2% ...
MERGE_KMER_SHARE = 0.5    # ... and units sharing at least half of their 31-mers
LOCUS_GAP = 1000          # unit k-mers elsewhere closer than this belong to one locus
FULL_COPY, PARTIAL_COPY = 0.9, 0.1
SIMPLE_MAX_PARTIAL = 0.75  # a simple repeat's partial copies elsewhere hold less than this of its unit
NEAR_GAP = 300            # near-identical copies: exact matches at most this far apart are chained ...
NEAR_SHIFT = 50           # ... when their offsets differ by at most this (an indel between the copies)
NEAR_ABUT = 0.98          # ... and the chain covers this much of a unit (the copies abut)
MAX_GAP_ALIGN = 2000      # longest stretch between exact matches that is aligned base by base
FIELDS = ["accession", "seq_id", "topology", "record_length", "start", "end", "unit_length", "copies",
          "exact_pieces", "partial_bases", "region_length", "fraction_of_record", "unit_gc", "identity",
          "differences", "flanking_inexact_bp", "unit_kmers_elsewhere", "full_copies_elsewhere",
          "partial_copies_elsewhere", "elsewhere", "simple", "features", "collapse", "reference", "datasets",
          "organism"]
SIMPLE_FIELDS = ["accession", "seq_id", "topology", "record_length", "start", "end", "unit_length", "copies",
                 "partial_bases", "region_length", "fraction_of_record", "unit_gc", "identity", "differences",
                 "partial_copies_elsewhere", "elsewhere", "features", "collapse", "reference", "datasets",
                 "organism"]

CODE = np.full(256, 4, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    CODE[b] = i
    CODE[b + 32] = i   # lower case


# ---------------------------------------------------------------- GenBank
def read_genbank(path):
    """[(seq_id, topology, sequence (str, upper case), [(type, start, end, label)])], 1-based closed."""
    records, rec, in_features, in_origin, feat, seq = [], None, False, False, None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("LOCUS"):
                w = line.split()
                rec = {"id": w[1], "topology": "circular" if "circular" in w else "linear", "features": []}
                seq, in_features, in_origin, feat = [], False, False, None
            elif line.startswith("FEATURES"):
                in_features = True
            elif line.startswith("ORIGIN"):
                in_features, in_origin = False, True
            elif line.startswith("//"):
                rec["seq"] = "".join(seq).upper()
                records.append(rec)
                in_origin = False
            elif in_origin:
                seq.append(re.sub(r"[^A-Za-z]", "", line))
            elif in_features and line.startswith("     ") and len(line) > 21:
                if line[5] != " ":
                    ftype, loc = line[5:21].strip(), line[21:].strip()
                    feat = None
                    if ftype in FEATURE_TYPES:
                        nums = [int(n) for n in re.findall(r"\d+", loc)]
                        if nums:
                            feat = [ftype, min(nums), max(nums), ""]
                            rec["features"].append(feat)
                elif feat is not None and not feat[3]:
                    m = re.match(r'\s+/(product|name|gene|mobile_element_type)="?([^"\n]*)', line)
                    if m:
                        feat[3] = m.group(2).strip()
    return [(r["id"], r["topology"], r["seq"], [tuple(f) for f in r["features"]]) for r in records]


# ---------------------------------------------------------------- repeat search
def kmer_values(codes):
    """2-bit codes of every k-mer (uint64) and whether it is all A/C/G/T."""
    m = len(codes) - K + 1
    if m <= 0:
        return np.empty(0, np.uint64), np.empty(0, bool)
    v = np.zeros(m, dtype=np.uint64)
    for i in range(K):
        v = (v << np.uint64(2)) | (codes[i:i + m] & 3).astype(np.uint64)
    bad = np.concatenate(([0], np.cumsum(codes == 4)))
    return v, (bad[K:K + m] - bad[:m]) == 0


def canonical_kmers(codes):
    """The smaller of each k-mer and its reverse complement, and whether it is all A/C/G/T."""
    f, ok = kmer_values(codes)
    comp = np.where(codes < 4, 3 - codes, 4).astype(np.uint8)[::-1]
    r, _ = kmer_values(comp)
    return np.minimum(f, r[::-1]), ok


def kmer_seeds(codes, min_d, max_d):
    """(j, d) pairs of identical exact k-mers at j and j+d, min_d <= d <= max_d."""
    v, ok = kmer_values(codes)
    if not len(v):
        return np.empty(0, np.int64), np.empty(0, np.int64)
    pos = np.nonzero(ok)[0]
    v = v[ok]
    order = np.argsort(v, kind="stable")   # stable: equal k-mers stay in position order
    vs, ps = v[order], pos[order]
    js, ds = [], []
    for r in range(1, PAIR_DEPTH + 1):
        if len(vs) <= r:
            break
        same = vs[r:] == vs[:-r]
        j, d = ps[:-r][same], ps[r:][same] - ps[:-r][same]
        keep = (d >= min_d) & (d <= max_d)
        js.append(j[keep])
        ds.append(d[keep])
    return np.concatenate(js).astype(np.int64), np.concatenate(ds).astype(np.int64)


def extend(codes, j0, j1, d):
    """Maximal [a, b) around [j0, j1) where codes[x] == codes[x+d] (and both are A/C/G/T)."""
    n = len(codes)

    def equal(lo, hi):
        a, b = codes[lo:hi], codes[lo + d:hi + d]
        return (a == b) & (a < 4)

    b, step = j1, 1024
    while b + d < n:
        hi = min(b + step, n - d)
        e = equal(b, hi)
        miss = np.nonzero(~e)[0]
        if len(miss):
            b += int(miss[0])
            break
        b, step = hi, step * 2
    a, step = j0, 1024
    while a > 0:
        lo = max(a - step, 0)
        e = equal(lo, a)
        miss = np.nonzero(~e)[0]
        if len(miss):
            a = lo + int(miss[-1]) + 1
            break
        a, step = lo, step * 2
    return a, b


def prepare(seq, circular, min_unit):
    """The text searched (a circular record padded at both ends), its padding, codes and seeds."""
    n = len(seq)
    pad = min(n, CIRCULAR_PAD) if circular else 0
    text = (seq[-pad:] + seq + seq[:pad]) if pad else seq
    codes = CODE[np.frombuffer(text.encode(), dtype=np.uint8)]
    j, d = kmer_seeds(codes, min_unit, n // 2)
    return text, pad, codes, j, d


def tandem_repeats(seq, circular, min_unit, prepared=None):
    """[(start0, region_length, unit_length)] in record coordinates (start0 0-based; the region may
    run past the end of a circular record), plus the number of whole-record periodic stretches
    that were too long to report."""
    n = len(seq)
    text, pad, codes, j, d = prepared or prepare(seq, circular, min_unit)
    if not len(j):
        return [], 0
    order = np.lexsort((j, d))
    j, d = j[order], d[order]
    # seeds of one diagonal whose k-mers overlap or touch form one exact stretch
    brk = np.ones(len(j), dtype=bool)
    brk[1:] = (d[1:] != d[:-1]) | (j[1:] - j[:-1] > K)
    starts = np.nonzero(brk)[0]
    ends = np.append(starts[1:], len(j)) - 1
    found, too_long = {}, 0
    for s0, e0 in zip(starts, ends):
        dd = int(d[s0])
        a, b = extend(codes, int(j[s0]), int(j[e0]) + K, dd)
        if b - a < dd:
            continue
        start0, length = a - pad, b - a + dd
        if not 0 <= start0 < n:
            continue   # the same repeat seen in the padding
        if length > n:
            too_long += 1
            continue
        unit = text[a:a + dd]
        if (unit + unit).find(unit, 1) != dd:
            continue   # not primitive: a multiple of a shorter period
        found[(start0, dd)] = (start0, length, dd)
    return sorted(found.values()), too_long


def edit_distance(x, y):
    if len(x) > MAX_GAP_ALIGN or len(y) > MAX_GAP_ALIGN:
        return max(len(x), len(y))
    prev = list(range(len(y) + 1))
    for i, cx in enumerate(x, 1):
        cur = [i] + [0] * len(y)
        for k, cy in enumerate(y, 1):
            cur[k] = min(prev[k] + 1, cur[k - 1] + 1, prev[k - 1] + (cx != cy))
        prev = cur
    return prev[-1]


def near_tandems(seq, circular, min_unit, min_identity, prepared):
    """Tandem duplications whose copies are not exact but at least min_identity identical: chains of
    exact matches between the copies (offsets within NEAR_SHIFT of each other for indels, at most
    NEAR_GAP apart) that cover a whole unit, so that the copies abut. Returns [(start0,
    region_length, unit_length, differences, identity, (deletion start0, deletion size), copies)]: the
    differences are the edit distance between consecutive copies (aligned base by base between the
    exact matches, plus any bases between the copies), and the deletion removes all but the last
    copy, cut at matching points so that the copy left is whole."""
    n = len(seq)
    text, pad, codes, j, d = prepared
    keep = d >= min_unit
    j, d = j[keep], d[keep]
    if not len(j):
        return []
    o = np.lexsort((j, d))
    j, d = j[o], d[o]
    brk = np.ones(len(j), dtype=bool)
    brk[1:] = (d[1:] != d[:-1]) | (j[1:] - j[:-1] != 1)
    st = np.nonzero(brk)[0]
    en = np.append(st[1:], len(j)) - 1
    segs = sorted(zip(j[st].tolist(), (j[en] + K).tolist(), d[st].tolist()))   # exact (start, end, offset)
    used = bytearray(len(segs))
    out = []
    for i, first in enumerate(segs):
        if used[i]:
            continue
        used[i] = 1
        chain, end, off = [first], first[1], first[2]
        k0 = i + 1
        while True:
            # the next exact match: of those starting within NEAR_GAP at a nearby offset, the one that
            # reaches farthest (a short chance match at another offset would derail the alignment)
            best, k = None, k0
            while k < len(segs) and segs[k][0] <= end + NEAR_GAP:
                t = segs[k]
                if not used[k] and t[1] > end and abs(t[2] - off) <= NEAR_SHIFT and (
                        best is None or (t[1], -abs(t[2] - off)) > (segs[best][1], -abs(segs[best][2] - off))):
                    best = k
                k += 1
            if best is None:
                break
            used[best] = 1
            chain.append(segs[best])
            end, off = segs[best][1], segs[best][2]
            while k0 < len(segs) and segs[k0][0] < chain[-1][0] - NEAR_GAP - MAX_GAP_ALIGN:
                k0 += 1
        a, d0 = chain[0][0], chain[0][2]
        span = end - a
        if span < NEAR_ABUT * d0 or not 0 <= a - pad < n:
            continue
        region = end + off - a
        if region > n:
            continue
        diffs, pe, pd = 0, chain[0][1], chain[0][2]
        for s, e, dd in chain[1:]:
            s2 = max(s, pe, pe + pd - dd)
            if e <= s2:
                continue
            diffs += edit_distance(text[pe:s2], text[pe + pd:s2 + dd])
            pe, pd = e, dd
        diffs += max(0, d0 - span)
        identity = 1 - diffs / max(span, d0)
        if diffs == 0 or identity < min_identity:
            continue   # exact arrays are found by tandem_repeats

        def offset_at(x):
            o_ = chain[0][2]
            for s, _, dd in chain:
                if s > x:
                    break
                o_ = dd
            return o_

        copies = 1 + int(span / d0 + (1 - NEAR_ABUT))   # span is about (copies - 1) units
        deletion = None
        for p in [a] + [s for s, _, _ in chain]:
            q = p
            for _ in range(copies - 1):
                q += offset_at(q)
            p0 = (p - pad) % n
            if not circular or p0 + q - p <= n:
                deletion = (p0, q - p)
                break
        out.append((a - pad, region, d0, diffs, identity, deletion, copies))
    return out


def overlaps(a0, alen, b0, blen, n):
    return any(a0 < b0 + s + blen and b0 + s < a0 + alen for s in (-n, 0, n))


def near_multiple(big, small, kmin=1):
    k = round(big / small)
    return k >= kmin and abs(big - k * small) <= max(2, MERGE_UNIT_DIFF * small)


# ---------------------------------------------------------------- rows
def overlapping(features, start0, length, n):
    """Labels of features overlapping [start0, start0+length) (wrapping a circular record)."""
    spans = [(start0 + 1, min(start0 + length, n))]
    if start0 + length > n:
        spans.append((1, start0 + length - n))
    labels = []
    for ftype, fs, fe, label in features:
        if any(fs <= e and fe >= s for s, e in spans):
            text = f"{ftype}:{label}" if label else ftype
            if text not in labels:
                labels.append(text)
    if len(labels) > MAX_FEATURES:
        labels = labels[:MAX_FEATURES] + [f"+{len(labels) - MAX_FEATURES} more"]
    return "; ".join(labels)


def collapse_line(seq_id, start0, length, unit, n, circular):
    """A GenomeDiff DEL of (copies-1) units that leaves one copy (and any partial copy), placed so
    that it does not cross the origin; the deleted stretch can be any window of that size in the
    repeat, since the repeat is periodic."""
    size = (length // unit - 1) * unit
    for offset in [unit] + list(range(0, length - size + 1)):
        p = start0 + offset
        if not circular or p + size <= n:
            return f"DEL\t.\t.\t{seq_id}\t{p % n + 1}\t{size}"
        if p >= n:
            return f"DEL\t.\t.\t{seq_id}\t{p - n + 1}\t{size}"
    return ""


def circular_codes(seq, circular):
    """A/C/G/T codes of a record, with its first K-1 bases again at the end if it is circular, so
    that its k-mers include those across the origin."""
    codes = CODE[np.frombuffer(seq.encode(), dtype=np.uint8)]
    return np.concatenate((codes, codes[:K - 1])) if circular and len(seq) >= K else codes


def copies_elsewhere(records, hits):
    """For each (record index, start0, length, unit sequence) in hits: the fraction of the unit's
    canonical k-mers found elsewhere in the genome, and the loci they fall in."""
    unit_kmers = []
    for _, _, _, u in hits:
        v, ok = canonical_kmers(circular_codes(u, True))   # a tandem unit is followed by itself
        unit_kmers.append(np.unique(v[ok]))
    wanted = np.unique(np.concatenate(unit_kmers)) if unit_kmers else np.empty(0, np.uint64)
    found = []   # per record: (positions, k-mers) of the genome's k-mers that are in some unit
    for seq_id, topology, seq, _ in records:
        v, ok = canonical_kmers(circular_codes(seq, topology == "circular"))
        idx = np.nonzero(ok & np.isin(v, wanted))[0]
        found.append((idx, v[idx]))
    out = []
    for (ri, start0, length, _), uk in zip(hits, unit_kmers):
        seen, loci, flank = set(), [], 0
        for rj, (pos, v) in enumerate(found):
            sel = np.isin(v, uk)
            p, kv = pos[sel], v[sel]
            if rj == ri:
                # leave out the tandem itself: k-mers starting from K-1 before it to its end
                n = len(records[ri][2])
                outside = (p - (start0 - K + 1)) % n >= length + K - 1
                p, kv = p[outside], kv[outside]
            if not len(p):
                continue
            order = np.argsort(p)
            p, kv = p[order], kv[order]
            cut = np.nonzero(np.diff(p) > LOCUS_GAP)[0] + 1
            for a, b in zip(np.concatenate(([0], cut)), np.concatenate((cut, [len(p)]))):
                lo, hi = int(p[a]) + 1, int(p[b - 1]) + K   # 1-based span of the locus
                if rj == ri:
                    # touching the tandem: inexact copies of the same array
                    n = len(records[ri][2])
                    if min((start0 + 1 - hi) % n, (lo - (start0 + length)) % n) <= LOCUS_GAP:
                        flank += hi - lo + 1
                        continue
                seen.update(kv[a:b].tolist())
                frac = len(np.unique(kv[a:b])) / len(uk)
                loci.append((frac, records[rj][0], lo, hi))
        loci.sort(reverse=True)
        out.append({
            "flanking_inexact_bp": flank,
            "unit_kmers_elsewhere": f"{len(seen) / len(uk):.3f}" if len(uk) else "",
            "full_copies_elsewhere": sum(f >= FULL_COPY for f, *_ in loci),
            "partial_copies_elsewhere": sum(PARTIAL_COPY <= f < FULL_COPY for f, *_ in loci),
            "elsewhere": " ".join(f"{sid}:{a}-{b}({f:.0%})" for f, sid, a, b in loci[:3] if f >= PARTIAL_COPY),
            "largest_elsewhere": loci[0][0] if loci else 0.0,
        })
    return out


def unit_of(seq, start0, unit):
    n = len(seq)
    return seq[start0:start0 + unit] if start0 + unit <= n else seq[start0:] + seq[:start0 + unit - n]


def kmer_set(unit_seq, cache):
    if unit_seq not in cache:
        v, ok = canonical_kmers(circular_codes(unit_seq, True))
        cache[unit_seq] = set(v[ok].tolist())
    return cache[unit_seq]


def same_array(a, b, cache):
    """Whether two exact runs (start0, length, unit length, unit sequence) belong to one array: the
    longer unit is within MERGE_UNIT_DIFF of the shorter (or 2 bp) of a whole multiple of it (a
    differing base leaves exact runs at near-multiple periods too, made of the shorter unit
    repeated), and the units share MERGE_KMER_SHARE of the larger one's k-mers (so a long
    duplication that merely contains a short array is not joined to it)."""
    small, big = sorted((a, b), key=lambda x: x[2])
    k = max(1, round(big[2] / small[2]))
    if abs(big[2] - k * small[2]) > max(2, MERGE_UNIT_DIFF * small[2]):
        return False
    ka, kb = kmer_set(small[3], cache), kmer_set(big[3], cache)
    return len(ka & kb) >= MERGE_KMER_SHARE * max(len(ka), len(kb))


def merge_runs(seq, circular, found):
    """Group the exact runs of one array that differing bases split (and the runs at near-multiple
    periods that span a differing base) into one. Returns [(start0, length, unit length, unit
    sequence, pieces)]: the unit is the group's shortest period, taken from its longest run with that
    period, and pieces counts the runs with that period."""
    n = len(seq)
    runs = sorted((s0, ln, d, unit_of(seq, s0, d)) for s0, ln, d in found)
    parent = list(range(len(runs)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    cache = {}
    for i, a in enumerate(runs):
        for j in range(i + 1, len(runs)):
            b = runs[j]
            gap = b[0] - (a[0] + a[1])
            if circular:
                gap = min(gap, a[0] + n - (b[0] + b[1]))   # across the origin
            if gap < min(a[2], b[2]) and root(i) != root(j) and same_array(a, b, cache):
                parent[root(j)] = root(i)
    groups = {}
    for i, r in enumerate(runs):
        groups.setdefault(root(i), []).append(r)
    out = []
    for members in groups.values():
        if circular and len(members) > 1:
            # a group joined across the origin: put its runs near the start after those near the end
            starts = [m[0] for m in members]
            if max(starts) - min(starts) > n // 2:
                members = [(m[0] + n if m[0] < n // 2 else m[0],) + m[1:] for m in members]
        s0 = min(m[0] for m in members)
        e0 = max(m[0] + m[1] for m in members)
        d0 = min(m[2] for m in members)
        base = [m for m in members if abs(m[2] - d0) <= max(2, MERGE_UNIT_DIFF * d0)]
        best = max(base, key=lambda m: m[1])
        out.append((s0 % n, min(e0 - s0, n), best[2], best[3], len(base)))
    return sorted(out)


def scan(job):
    acc, path, min_unit, min_copies, max_fraction, simple_partial_ok, near_unit, min_identity = job
    rows, too_long, hits = [], 0, []
    records = read_genbank(path)
    for ri, (seq_id, topology, seq, features) in enumerate(records):
        n, circular = len(seq), topology == "circular"
        prepared = prepare(seq, circular, min_unit)
        found, tl = tandem_repeats(seq, circular, min_unit, prepared)
        too_long += tl
        arrays = merge_runs(seq, circular, found)

        def add(start0, length, unit, u, pieces, diffs, identity, collapse, copies=None):
            copies = copies or length // unit
            partial = max(0, length - copies * unit)
            if copies < min_copies or length >= max_fraction * n:
                return
            hits.append((ri, start0, length, u))
            rows.append({
                "accession": acc, "seq_id": seq_id, "topology": topology, "record_length": n,
                "start": start0 + 1, "end": (start0 + length - 1) % n + 1, "unit_length": unit,
                "copies": copies, "exact_pieces": pieces, "partial_bases": partial, "region_length": length,
                "fraction_of_record": f"{length / n:.4f}",
                "unit_gc": f"{(u.count('G') + u.count('C')) / unit:.3f}",
                "identity": identity, "differences": diffs,
                "features": overlapping(features, start0, length, n), "collapse": collapse, "unit": u,
            })

        for start0, length, unit, u, pieces in arrays:
            add(start0, length, unit, u, pieces, 0 if pieces == 1 else "", "1" if pieces == 1 else "",
                collapse_line(seq_id, start0, length, unit, n, circular))
        if near_unit:
            near = near_tandems(seq, circular, max(near_unit, min_unit), min_identity, prepared)
            # drop what is an exact array, a multiple of a period found here, or found twice
            near.sort(key=lambda x: -x[1])
            kept = []
            for x in near:
                start0, length, unit = x[:3]
                if any(overlaps(start0, length, s, ln, n) and near_multiple(unit, d_)
                       for s, ln, d_, *_ in arrays + [y[:3] for y in kept]):
                    continue
                kept.append(x)
            for start0, length, unit, diffs, identity, deletion, copies in kept:
                u = (seq + seq)[start0:start0 + unit]
                collapse = f"DEL\t.\t.\t{seq_id}\t{deletion[0] + 1}\t{deletion[1]}" if deletion else ""
                add(start0, length, unit, u, "", diffs, f"{identity:.5f}", collapse, copies)
    for r, e in zip(rows, copies_elsewhere(records, hits)):
        largest = e.pop("largest_elsewhere")
        r.update(e)
        r["simple"] = "yes" if (r["exact_pieces"] in (1, "") and not r["flanking_inexact_bp"]
                                and not r["full_copies_elsewhere"]
                                and (not r["partial_copies_elsewhere"]
                                     or (r["unit_length"] > simple_partial_ok and largest < SIMPLE_MAX_PARTIAL))) else "no"
    # near-identical copies overlapping a repeat of an unrelated period: a complex locus, not simple
    for r in rows:
        if r["exact_pieces"] == "" and any(
                o is not r and o["seq_id"] == r["seq_id"]
                and overlaps(r["start"] - 1, r["region_length"], o["start"] - 1, o["region_length"], r["record_length"])
                and not near_multiple(max(r["unit_length"], o["unit_length"]), min(r["unit_length"], o["unit_length"]))
                for o in rows):
            r["simple"] = "no"
    return acc, path, rows, too_long


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("accessions", nargs="*", metavar="ACC")
    p.add_argument("--all", action="store_true", help="every assembly with a test reviewed ok")
    p.add_argument("--min-unit", type=int, default=250, help="shortest repeat unit, bp (default 250)")
    p.add_argument("--min-copies", type=int, default=2, help="fewest full copies (default 2)")
    p.add_argument("--max-fraction", type=float, default=0.2,
                   help="the whole repeat must be less than this fraction of its record (default 0.2)")
    p.add_argument("--simple-partial-ok", type=int, default=2000,
                   help="units longer than this (bp) can be simple despite partial copies elsewhere")
    p.add_argument("--near-unit", type=int, default=2000,
                   help="also report tandem duplications whose copies are near-identical, for units of at "
                        "least this many bp (default 2000; 0: exact repeats only)")
    p.add_argument("--min-identity", type=float, default=0.97,
                   help="near-identical copies: least identity (default 0.97)")
    p.add_argument("--all-repeats", action="store_true",
                   help="every repeat found, with every column, not only the simple ones")
    p.add_argument("-o", "--output", help="CSV to write (default: standard output)")
    p.add_argument("--threads", type=int, default=8)
    args = p.parse_args()
    if bool(args.all) == bool(args.accessions):
        p.error("give accessions or --all")
    if args.min_unit < K:
        p.error(f"--min-unit must be at least {K}")
    output = os.path.abspath(args.output) if args.output else None
    os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

    ok = [r for r in csv_rows() if r["review"] == "ok"]
    known = {r["accession"] for r in ok}
    unknown = [a for a in args.accessions if a not in known]
    if unknown:
        sys.exit(f"not dcasm assemblies (no test reviewed ok): {' '.join(unknown)}")
    wanted = known if args.all else set(args.accessions)
    files, organism = {}, {}
    for r in ok:
        if r["accession"] in wanted:
            path = layout.test_reference_path(r)
            files.setdefault((r["accession"], path), []).extend(
                f"{r['test_reads']}:{run}" for run, _ in test_runs(r))
            organism[r["accession"]] = r["organism"]
    missing = sorted(path for _, path in files if not os.path.exists(path))
    if missing:
        sys.exit(f"{len(missing)} reference(s) not built (bin/dcasm build), e.g. {missing[0]}")

    jobs = [(acc, path, args.min_unit, args.min_copies, args.max_fraction, args.simple_partial_ok,
             args.near_unit, args.min_identity) for acc, path in sorted(files)]
    merged, too_long = {}, 0
    with Pool(args.threads) as pool:
        for i, (acc, path, rows, tl) in enumerate(pool.imap_unordered(scan, jobs), 1):
            too_long += tl
            for r in rows:
                # the same repeat in an assembly's reference and a test's own: one row naming both
                key = (acc, r["seq_id"], r["start"], r["unit_length"], r["region_length"], r.pop("unit"))
                m = merged.setdefault(key, dict(r, reference=[], datasets=[], organism=organism[acc]))
                m["reference"].append(path)
                m["datasets"] += files[(acc, path)]
            if i % 50 == 0:
                print(f"  {i}/{len(jobs)} references scanned", file=sys.stderr, flush=True)
    rows = sorted(merged.values(), key=lambda r: (r["accession"], r["seq_id"], r["start"], r["unit_length"]))
    for r in rows:
        r["reference"] = " ".join(sorted(set(r["reference"])))
        r["datasets"] = " ".join(sorted(set(r["datasets"])))
    n_found = len(rows)
    if not args.all_repeats:
        rows = [r for r in rows if r["simple"] == "yes"]

    f = open(output, "w", newline="") if output else sys.stdout
    w = csv.DictWriter(f, fieldnames=FIELDS if args.all_repeats else SIMPLE_FIELDS, lineterminator="\n",
                       extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
    if output:
        f.close()
    genomes = {r["accession"] for r in rows}
    by_copies = {}
    for r in rows:
        by_copies[r["copies"]] = by_copies.get(r["copies"], 0) + 1
    print(f"{len({a for a, _ in files})} assemblies ({len(files)} references) scanned: "
          f"tandem repeats (unit >= {args.min_unit} bp, < {args.max_fraction:g} of its record): "
          f"{n_found} repeat(s); {'' if args.all_repeats else 'written, the simple ones: '}"
          f"{len(rows)} in {len(genomes)} genome(s); by copies: "
          + ", ".join(f"{c}: {n}" for c, n in sorted(by_copies.items()))
          + (f"; {too_long} periodic stretch(es) longer than their record skipped" if too_long else ""),
          file=sys.stderr)


if __name__ == "__main__":
    main()
