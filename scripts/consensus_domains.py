#!/usr/bin/env python3
"""
consensus_domains.py

Combine the domain BEDs of replicates of one sample into consensus domains.

Procedure, per chromosome:
  1. Count, at every position, how many replicates have a domain there.
  2. Keep stretches covered by >= --min-reps replicates (capped at the number
     of replicates given, so a single replicate passes through unchanged).
  3. Join consensus stretches whose gap is shorter than --max-gap bp.
  4. Discard consensus domains shorter than --min-length bp.

Output:
  --out-bed  BED6: chrom start end name score .
             score = 1000 * mean fraction of replicates covering the domain
  --out-tsv  per-domain details: length, mean replicate support, number and
             names of replicates overlapping the domain, merged gap bp
"""

import argparse
import sys


def read_bed(path):
    """Intervals per chromosome, plus chromosome order of first appearance."""
    ivs, order = {}, []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split("\t")
            chrom, s, e = f[0], int(f[1]), int(f[2])
            if chrom not in ivs:
                ivs[chrom] = []
                order.append(chrom)
            if e > s:
                ivs[chrom].append((s, e))
    return ivs, order


def coverage_segments(per_rep):
    """[(start, end, depth)] with depth = number of replicates covering it.
    per_rep: list (one per replicate) of interval lists on one chromosome."""
    events = []
    for ivs in per_rep:
        # merge a replicate's own overlaps so it counts at most once
        for s, e in merge_intervals(ivs):
            events.append((s, 1))
            events.append((e, -1))
    events.sort()
    segs, depth, prev = [], 0, None
    i = 0
    while i < len(events):
        pos = events[i][0]
        if prev is not None and depth > 0 and pos > prev:
            segs.append((prev, pos, depth))
        while i < len(events) and events[i][0] == pos:
            depth += events[i][1]
            i += 1
        prev = pos
    return segs


def merge_intervals(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--beds", nargs="+", required=True, help="replicate domain BEDs")
    ap.add_argument("--labels", nargs="+", help="replicate labels (default: rep1, rep2 ...)")
    ap.add_argument("--name", required=True, help="sample name, prefix for domain names")
    ap.add_argument("--min-reps", type=int, default=2)
    ap.add_argument("--max-gap", type=int, default=20000)
    ap.add_argument("--min-length", type=int, default=20000)
    ap.add_argument("--out-bed", required=True)
    ap.add_argument("--out-tsv")
    a = ap.parse_args()

    n = len(a.beds)
    labels = a.labels or ["rep%d" % (i + 1) for i in range(n)]
    if len(labels) != n:
        sys.exit("ERROR: %d BEDs but %d labels" % (n, len(labels)))
    min_reps = min(a.min_reps, n)
    if min_reps < 1:
        sys.exit("ERROR: --min-reps must be >= 1")

    reps, chrom_order = [], []
    for path in a.beds:
        ivs, order = read_bed(path)
        reps.append(ivs)
        chrom_order += [c for c in order if c not in chrom_order]
        print("%s: %d domains, %.1f Mb" % (path, sum(len(v) for v in ivs.values()),
                                           sum(e - s for v in ivs.values() for s, e in v) / 1e6))

    domains = []
    n_gap_merges = n_before_filter = 0
    for chrom in chrom_order:
        per_rep = [r.get(chrom, []) for r in reps]
        segs = coverage_segments(per_rep)
        # consensus stretches, with depth-weighted bp for the support score
        runs = []   # [start, end, depth_bp, merged_gap_bp]
        for s, e, d in segs:
            if d < min_reps:
                continue
            if runs and s == runs[-1][1]:
                runs[-1][1] = e
                runs[-1][2] += d * (e - s)
            else:
                runs.append([s, e, d * (e - s), 0])
        merged = []
        for r in runs:
            if merged and r[0] - merged[-1][1] < a.max_gap:
                prev = merged[-1]
                prev[3] += r[0] - prev[1]
                prev[1], prev[2] = r[1], prev[2] + r[2]
                n_gap_merges += 1
            else:
                merged.append(r)
        n_before_filter += len(merged)
        for s, e, depth_bp, gap_bp in merged:
            if e - s < a.min_length:
                continue
            covered_bp = (e - s) - gap_bp
            support = depth_bp / (covered_bp * n) if covered_bp > 0 else 0.0
            overlapping = [labels[i] for i, ivs in enumerate(per_rep)
                           if any(rs < e and re > s for rs, re in ivs)]
            domains.append((chrom, s, e, support, overlapping, gap_bp))

    with open(a.out_bed, "w") as bed:
        for k, (chrom, s, e, sup, _, _) in enumerate(domains, 1):
            bed.write("%s\t%d\t%d\t%s_consensus%d\t%d\t.\n"
                      % (chrom, s, e, a.name, k, int(round(1000 * sup))))
    if a.out_tsv:
        with open(a.out_tsv, "w") as tsv:
            tsv.write("chrom\tstart\tend\tname\tlength_bp\tmean_replicate_support\t"
                      "n_replicates_overlapping\treplicates_overlapping\tmerged_gap_bp\n")
            for k, (chrom, s, e, sup, ov, gap) in enumerate(domains, 1):
                tsv.write("%s\t%d\t%d\t%s_consensus%d\t%d\t%.4f\t%d\t%s\t%d\n"
                          % (chrom, s, e, a.name, k, e - s, sup, len(ov), ",".join(ov), gap))

    total = sum(d[2] - d[1] for d in domains)
    print("replicates: %d (%s); consensus needs >= %d" % (n, ",".join(labels), min_reps))
    print("gaps < %d bp merged: %d; consensus domains before length filter: %d"
          % (a.max_gap, n_gap_merges, n_before_filter))
    print("%d consensus domains >= %d bp, %.1f Mb total" % (len(domains), a.min_length, total / 1e6))


if __name__ == "__main__":
    main()
