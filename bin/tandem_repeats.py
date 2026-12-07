#!/usr/bin/env python3
"""Find exact tandem repeats in dcasm's references: two or more exact, head-to-tail copies of a
unit of at least --min-unit bp (default 200). One row per tandem repeat, for planning
simulations: collapsing a repeat to one copy in a simulated reference and mapping the pair's real
reads to it should show a duplication (or amplification) that software ought to detect.

  bin/tandem_repeats.py --all -o tandem_repeats.csv
  bin/tandem_repeats.py GCA_057812215.1 GCA_022591895.1

A tandem repeat with period d is a maximal stretch [a, a+L+d) where s[x] == s[x+d] for every x in
[a, a+L) (A, C, G and T only; any other base never matches), with L >= d, so it holds at least two
full copies of its d-bp unit, plus partial_bases of a further copy. The whole repeat (all of its
copies) must be less than --max-fraction (default 0.2) of the record it is on, so that collapsing it
leaves most of the chromosome or plasmid in place. Only primitive units are
reported (a unit that is itself repeated, such as a 210-bp stretch of a 30-bp VNTR, is not), so
short-period arrays and homopolymers never appear. Circular records are scanned across their
origin. Every reference an ok test uses is scanned (a test's own reference too), and each row
names the reference and the datasets that use it.

Columns: accession, seq_id, topology, record_length, start, end (1-based, the whole repeat;
end < start when it crosses the origin of a circular record), unit_length, copies, partial_bases,
region_length, fraction_of_record (region_length / record_length), unit_gc, flanking_inexact_bp,
unit_kmers_elsewhere, full_copies_elsewhere, partial_copies_elsewhere, elsewhere, features (overlapping CDS/rRNA/tRNA/mobile_element), collapse (a
GenomeDiff DEL that leaves one copy, for gdtools APPLY), reference, datasets
(<test_reads>:<sra_run>), organism.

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
LOCUS_GAP = 1000          # unit k-mers elsewhere closer than this belong to one locus
FULL_COPY, PARTIAL_COPY = 0.9, 0.1
FIELDS = ["accession", "seq_id", "topology", "record_length", "start", "end", "unit_length", "copies",
          "partial_bases", "region_length", "fraction_of_record", "unit_gc", "flanking_inexact_bp", "unit_kmers_elsewhere",
          "full_copies_elsewhere", "partial_copies_elsewhere", "elsewhere", "features", "collapse", "reference", "datasets",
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


def tandem_repeats(seq, circular, min_unit):
    """[(start0, region_length, unit_length)] in record coordinates (start0 0-based; the region may
    run past the end of a circular record), plus the number of whole-record periodic stretches
    that were too long to report."""
    n = len(seq)
    pad = min(n, CIRCULAR_PAD) if circular else 0
    text = (seq[-pad:] + seq + seq[:pad]) if pad else seq
    codes = CODE[np.frombuffer(text.encode(), dtype=np.uint8)]
    j, d = kmer_seeds(codes, min_unit, n // 2)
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
        })
    return out


def scan(job):
    acc, path, min_unit, min_copies, max_fraction = job
    rows, too_long, hits = [], 0, []
    records = read_genbank(path)
    for ri, (seq_id, topology, seq, features) in enumerate(records):
        n, circular = len(seq), topology == "circular"
        found, tl = tandem_repeats(seq, circular, min_unit)
        too_long += tl
        for start0, length, unit in found:
            copies = length // unit
            if copies < min_copies or length >= max_fraction * n:
                continue
            u = seq[start0:start0 + unit] if start0 + unit <= n else seq[start0:] + seq[:start0 + unit - n]
            hits.append((ri, start0, length, u))
            rows.append({
                "accession": acc, "seq_id": seq_id, "topology": topology, "record_length": n,
                "start": start0 + 1, "end": (start0 + length - 1) % n + 1, "unit_length": unit,
                "copies": copies, "partial_bases": length % unit, "region_length": length,
                "fraction_of_record": f"{length / n:.4f}",
                "unit_gc": f"{(u.count('G') + u.count('C')) / unit:.3f}",
                "features": overlapping(features, start0, length, n),
                "collapse": collapse_line(seq_id, start0, length, unit, n, circular), "unit": u,
            })
    for r, e in zip(rows, copies_elsewhere(records, hits)):
        r.update(e)
    return acc, path, rows, too_long


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("accessions", nargs="*", metavar="ACC")
    p.add_argument("--all", action="store_true", help="every assembly with a test reviewed ok")
    p.add_argument("--min-unit", type=int, default=200, help="shortest repeat unit, bp (default 200)")
    p.add_argument("--min-copies", type=int, default=2, help="fewest full copies (default 2)")
    p.add_argument("--max-fraction", type=float, default=0.2,
                   help="the whole repeat must be less than this fraction of its record (default 0.2)")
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

    jobs = [(acc, path, args.min_unit, args.min_copies, args.max_fraction) for acc, path in sorted(files)]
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

    f = open(output, "w", newline="") if output else sys.stdout
    w = csv.DictWriter(f, fieldnames=FIELDS, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    if output:
        f.close()
    genomes = {r["accession"] for r in rows}
    by_copies = {}
    for r in rows:
        by_copies[r["copies"]] = by_copies.get(r["copies"], 0) + 1
    print(f"{len({a for a, _ in files})} assemblies ({len(files)} references) scanned: {len(genomes)} with "
          f"a tandem repeat (unit >= {args.min_unit} bp, < {args.max_fraction:g} of its record), "
          f"{len(rows)} repeat(s); by copies: "
          + ", ".join(f"{c}: {n}" for c, n in sorted(by_copies.items()))
          + (f"; {too_long} periodic stretch(es) longer than their record skipped" if too_long else ""),
          file=sys.stderr)


if __name__ == "__main__":
    main()
