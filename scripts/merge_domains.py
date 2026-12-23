#!/usr/bin/env python3
"""
merge_domains.py

Combine histoneHMM bin posteriors from phase-shifted tilings into domains.

Input: the <prefix>-em-posterior.txt files written by histoneHMM_call_regions.R
for each phase (columns include chrom, start [1-based], end, and the posterior
column for the modified state, "lowly.expressed" in histoneHMM's naming -
histoneHMM calls regions on that column).

Procedure, per chromosome, at STEP resolution (10 kb sub-windows):
  1. Every phase bin with posterior > --cutoff is "enriched". For each
     sub-window count: evaluated = phase bins covering it that were in the
     histoneHMM input; support = enriched phase bins covering it.
  2. A sub-window is called if support >= --min-support (default 3, a
     majority of 5 phases; domain edges accurate to ~1 step). With 1 it is
     the union of all enriched 50 kb bins, i.e. overlapping or touching
     enriched bins merge into one domain (edges widened by up to
     BIN - STEP on each side). Phase bins removed for
     exclusion regions (or missing at chromosome ends) abstain: a sub-window
     evaluated by fewer than --min-support phases is called if all of them
     are enriched.
  3. Neighbouring domains are joined if the gap between them is shorter than
     --max-gap bp (default 20000; gaps come in STEP units, so with 10 kb steps
     only 10 kb gaps are joined). Domains separated only by sub-windows that no
     phase evaluated (bins removed because of exclusion regions) are also
     joined if that gap is <= --max-bridge bp.
  4. Domains shorter than --min-length bp (default 20000) are discarded.

Output:
  --out-bed       BED6: chrom start end name score(=1000*mean posterior) .
  --out-tsv       per-domain details
  --out-bedgraph  mean posterior per sub-window (sub-windows with evaluated > 0)
"""

import argparse
import sys


def read_chrom_sizes(path):
    sizes = {}
    with open(path) as fh:
        for line in fh:
            if line.strip():
                name, length = line.split("\t")[:2]
                sizes[name] = int(length)
    return sizes


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--posteriors", nargs="+", required=True)
    ap.add_argument("--chrom-sizes", required=True)
    ap.add_argument("--name", default="sample", help="prefix for domain names")
    ap.add_argument("--bin-size", type=int, default=50000)
    ap.add_argument("--step", type=int, default=10000)
    ap.add_argument("--posterior-col", default="lowly.expressed",
                    help="posterior column of the MODIFIED state (histoneHMM's naming)")
    ap.add_argument("--cutoff", type=float, default=0.5)
    ap.add_argument("--min-support", type=int, default=3)
    ap.add_argument("--max-gap", type=int, default=20000,
                    help="join domains whose gap is shorter than this (bp); 0 = never")
    ap.add_argument("--max-bridge", type=int, default=100000,
                    help="join domains across gaps made only of excluded bins, up to this (bp); 0 = never")
    ap.add_argument("--min-length", type=int, default=20000)
    ap.add_argument("--out-bed", required=True)
    ap.add_argument("--out-tsv")
    ap.add_argument("--out-bedgraph")
    a = ap.parse_args()

    if a.bin_size % a.step:
        sys.exit("ERROR: --bin-size must be a multiple of --step")
    if a.min_support > len(a.posteriors):
        sys.exit("ERROR: --min-support (%d) > number of phases (%d)" % (a.min_support, len(a.posteriors)))
    per_bin = a.bin_size // a.step
    sizes = read_chrom_sizes(a.chrom_sizes)

    support, evaluated, post_sum = {}, {}, {}

    def arrays(chrom):
        if chrom not in support:
            if chrom not in sizes:
                sys.exit("ERROR: chromosome %s not in %s" % (chrom, a.chrom_sizes))
            n = -(-sizes[chrom] // a.step)
            support[chrom], evaluated[chrom], post_sum[chrom] = [0] * n, [0] * n, [0.0] * n
        return support[chrom], evaluated[chrom], post_sum[chrom]

    for path in a.posteriors:
        n_rows = n_enriched = 0
        with open(path) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            try:
                ic, i_s, ie, ip = (header.index(x) for x in ("chrom", "start", "end", a.posterior_col))
            except ValueError:
                sys.exit("ERROR: %s lacks one of chrom/start/end/%s; header: %s"
                         % (path, a.posterior_col, header))
            for line in fh:
                f = line.rstrip("\n").split("\t")
                start0, end = int(f[i_s]) - 1, int(f[ie])
                if end - start0 != a.bin_size or start0 % a.step:
                    sys.exit("ERROR: %s: bin %s:%s-%s is not a %d bp bin on the %d bp grid"
                             % (path, f[ic], f[i_s], f[ie], a.bin_size, a.step))
                p = float(f[ip]) if f[ip] not in ("NA", "") else 0.0
                sup, ev, ps = arrays(f[ic])
                i0 = start0 // a.step
                hit = p > a.cutoff
                for i in range(i0, i0 + per_bin):
                    ev[i] += 1
                    ps[i] += p
                    if hit:
                        sup[i] += 1
                n_rows += 1
                n_enriched += hit
        print("%s: %d bins, %d enriched (%.1f%%)" % (path, n_rows, n_enriched,
                                                      100.0 * n_enriched / max(n_rows, 1)))

    chrom_order = [c for c in sizes if c in support]
    domains = []
    n_before_filter = n_bridges = n_gap_merges = 0
    for chrom in chrom_order:
        sup, ev, ps = support[chrom], evaluated[chrom], post_sum[chrom]
        n = len(sup)
        # runs of called sub-windows: [a, b)
        # excluded phase bins abstain: a sub-window evaluated by fewer than
        # --min-support phases is called if all its evaluating bins are enriched
        called = [ev[k] > 0 and sup[k] >= min(a.min_support, ev[k]) for k in range(n)]
        runs, i = [], 0
        while i < n:
            if called[i]:
                j = i
                while j < n and called[j]:
                    j += 1
                runs.append([i, j, 0, 0])   # start, end, bridged bp, merged gap bp
                i = j
            else:
                i += 1
        # join across short gaps, and across gaps made only of never-evaluated
        # (excluded) sub-windows
        merged = []
        for r in runs:
            if merged:
                prev = merged[-1]
                gap_bp = (r[0] - prev[1]) * a.step
                if gap_bp < a.max_gap:
                    prev[1] = r[1]
                    prev[3] += gap_bp
                    n_gap_merges += 1
                    continue
                if (a.max_bridge > 0 and gap_bp <= a.max_bridge
                        and all(ev[g] == 0 for g in range(prev[1], r[0]))):
                    prev[1] = r[1]
                    prev[2] += gap_bp
                    n_bridges += 1
                    continue
            merged.append(r)
        n_before_filter += len(merged)
        for s, e, bridged, gapped in merged:
            start, end = s * a.step, min(e * a.step, sizes[chrom])
            if end - start < a.min_length:
                continue
            idx = [k for k in range(s, e) if ev[k] > 0]
            mean_post = sum(ps[k] / ev[k] for k in idx) / len(idx) if idx else 0.0
            mean_sup = sum(sup[k] / ev[k] for k in idx) / len(idx) if idx else 0.0
            domains.append((chrom, start, end, mean_post, mean_sup, bridged, gapped))

    with open(a.out_bed, "w") as bed:
        for k, (chrom, start, end, mp, _, _, _) in enumerate(domains, 1):
            bed.write("%s\t%d\t%d\t%s_domain%d\t%d\t.\n"
                      % (chrom, start, end, a.name, k, int(round(1000 * mp))))
    if a.out_tsv:
        with open(a.out_tsv, "w") as tsv:
            tsv.write("chrom\tstart\tend\tname\tlength_bp\tmean_posterior\t"
                      "mean_phase_support\tbridged_excluded_bp\tmerged_gap_bp\n")
            for k, (chrom, start, end, mp, ms, br, gp) in enumerate(domains, 1):
                tsv.write("%s\t%d\t%d\t%s_domain%d\t%d\t%.4f\t%.4f\t%d\t%d\n"
                          % (chrom, start, end, a.name, k, end - start, mp, ms, br, gp))
    if a.out_bedgraph:
        with open(a.out_bedgraph, "w") as bg:
            bg.write('track type=bedGraph name="%s histoneHMM posterior" '
                     'description="mean posterior over %d phases, %d bp steps"\n'
                     % (a.name, len(a.posteriors), a.step))
            for chrom in chrom_order:
                ev, ps = evaluated[chrom], post_sum[chrom]
                for i in range(len(ev)):
                    if ev[i]:
                        bg.write("%s\t%d\t%d\t%.4f\n" % (chrom, i * a.step,
                                                         min((i + 1) * a.step, sizes[chrom]),
                                                         ps[i] / ev[i]))

    total = sum(d[2] - d[1] for d in domains)
    print("gaps < %d bp merged: %d; excluded gaps bridged: %d; domains before length filter: %d"
          % (a.max_gap, n_gap_merges, n_bridges, n_before_filter))
    print("%d domains >= %d bp, %.1f Mb total, median %.0f kb"
          % (len(domains), a.min_length, total / 1e6,
             (sorted(d[2] - d[1] for d in domains)[len(domains) // 2] / 1e3) if domains else 0))


if __name__ == "__main__":
    main()
