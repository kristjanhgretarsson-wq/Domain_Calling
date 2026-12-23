#!/usr/bin/env python3
"""
count_bins.py

Count fragments of a (pre-filtered) BAM into phase-shifted genomic bins and
write one histoneHMM input table per phase.

Each fragment is counted once, at its midpoint:
  * paired-end: only pairs where BOTH mates are present in the input (so a
    pair is dropped if either mate failed the MAPQ/flag filter); fragment =
    leftmost mate position + TLEN
  * single-end (--single-end): read 5' end shifted by --fragment-length/2
    towards its 3' end
Fragments whose midpoint lies in an --exclude region are dropped.

Midpoints are counted into STEP-sized sub-windows; a BIN-sized bin is the sum
of BIN/STEP consecutive sub-windows. Phase p (offset = p*STEP) tiles each
chromosome with non-overlapping bins starting at the offset; the last partial
bin is dropped (as histoneHMM does). Bins with more than --max-excluded-frac
of their length in exclusion regions are left out of the table, so histoneHMM
treats their neighbours as adjacent.

Output (in --outdir):
  phase_<offset>.txt   tab-separated, columns as written by histoneHMM's own
                       preprocessing: chrom start end signal bin.type bin.expr
                       (start is 1-based, end inclusive)
  phase_<offset>.excluded.bed   bins left out because of exclusion regions
  chrom.sizes.used     chromosomes that were analysed
  count_stats.tsv      fragment counting statistics

With --jobs N, chromosomes are counted in N parallel workers (one
`samtools view BAM chrom` each; the BAM must be coordinate-sorted and indexed).

Needs only the Python standard library plus samtools on PATH (or SAM text on
stdin with --bam -).
"""

import argparse
import bisect
import multiprocessing
import os
import re
import shlex
import subprocess
import sys
from array import array

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
REF_OPS = set("MDN=X")


def read_chrom_sizes(path, regex):
    pat = re.compile(regex)
    sizes = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            name, length = line.split("\t")[:2]
            if pat.search(name):
                sizes[name] = int(length)
    return sizes


def read_exclusions(paths, chroms):
    """Merged, sorted exclusion intervals per chromosome: {chrom: (starts, ends)}."""
    raw = {c: [] for c in chroms}
    for path in paths:
        with open(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.split("\t")
                if f[0] in raw:
                    raw[f[0]].append((int(f[1]), int(f[2])))
    merged = {}
    for chrom, ivs in raw.items():
        ivs.sort()
        starts, ends = [], []
        for s, e in ivs:
            if starts and s <= ends[-1]:
                ends[-1] = max(ends[-1], e)
            else:
                starts.append(s)
                ends.append(e)
        merged[chrom] = (starts, ends)
    return merged


def in_intervals(starts, ends, x):
    i = bisect.bisect_right(starts, x) - 1
    return i >= 0 and x < ends[i]


def overlap_bp(starts, ends, a, b):
    """bp of [a, b) covered by merged intervals."""
    total = 0
    i = max(bisect.bisect_right(starts, a) - 1, 0)
    while i < len(starts) and starts[i] < b:
        lo, hi = max(starts[i], a), min(ends[i], b)
        if hi > lo:
            total += hi - lo
        i += 1
    return total


def ref_length(cigar):
    return sum(int(n) for n, op in CIGAR_RE.findall(cigar) if op in REF_OPS)


def sam_lines(bam, region=None):
    if bam == "-":
        yield from sys.stdin
        return
    # SAMTOOLS env var: alternative samtools command (e.g. a full path)
    cmd = shlex.split(os.environ.get("SAMTOOLS", "samtools")) + ["view", bam] + ([region] if region else [])
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    yield from proc.stdout
    if proc.wait() != 0:
        raise RuntimeError("samtools view failed: %s" % " ".join(cmd))


def paired_midpoints(lines, stats):
    """Yield (chrom, midpoint) for pairs whose two mates are both present."""
    pending = {}            # qname -> (pos, tlen, mate_pos) of first mate seen
    cur_chrom = None
    n = 0
    for line in lines:
        if line.startswith("@"):
            continue
        f = line.split("\t", 9)
        flag = int(f[1])
        stats["alignments"] += 1
        # proper pair, mapped, primary, mate on same chromosome
        if (flag & 0x1) == 0 or (flag & 0x2) == 0 or (flag & 0xB0C) or f[6] != "=":
            stats["alignments_skipped"] += 1
            continue
        chrom, pos, tlen = f[2], int(f[3]), int(f[8])
        if chrom != cur_chrom:
            stats["unpaired_alignments"] += len(pending)
            pending.clear()
            cur_chrom = chrom
        name = f[0]
        mate = pending.pop(name, None)
        if mate is None:
            pending[name] = (pos, tlen, int(f[7]))
            n += 1
            if n % 1000000 == 0:
                # mates that should already have appeared were filtered out
                dead = [k for k, v in pending.items() if v[2] < pos]
                stats["unpaired_alignments"] += len(dead)
                for k in dead:
                    del pending[k]
            continue
        # pick the mate with positive TLEN (the leftmost one)
        if tlen > 0:
            left, flen = pos, tlen
        elif mate[1] > 0:
            left, flen = mate[0], mate[1]
        else:
            stats["pairs_zero_tlen"] += 1
            continue
        stats["pairs"] += 1
        yield chrom, (left - 1) + flen // 2
    stats["unpaired_alignments"] += len(pending)


def single_midpoints(lines, stats, frag_len):
    half = frag_len // 2
    for line in lines:
        if line.startswith("@"):
            continue
        f = line.split("\t", 9)
        flag = int(f[1])
        stats["alignments"] += 1
        if flag & 0xB04:
            stats["alignments_skipped"] += 1
            continue
        start0 = int(f[3]) - 1
        if flag & 0x10:
            five = start0 + ref_length(f[5])
            mid = five - half
        else:
            mid = start0 + half
        stats["pairs"] += 1
        yield f[2], max(mid, 0)


STAT_KEYS = ("alignments", "alignments_skipped", "unpaired_alignments",
             "pairs_zero_tlen", "pairs", "fragments_other_chrom",
             "fragments_excluded", "fragments_counted")


def new_stats():
    return {k: 0 for k in STAT_KEYS}


def count_stream(lines, counts, excl, step, single_end, frag_len, stats):
    """Add fragment midpoints from SAM lines into counts {chrom: array}."""
    frags = (single_midpoints(lines, stats, frag_len) if single_end
             else paired_midpoints(lines, stats))
    for chrom, mid in frags:
        c = counts.get(chrom)
        if c is None:
            stats["fragments_other_chrom"] += 1
            continue
        s, e = excl[chrom]
        if s and in_intervals(s, e, mid):
            stats["fragments_excluded"] += 1
            continue
        idx = mid // step
        if idx >= len(c):
            idx = len(c) - 1
        c[idx] += 1
        stats["fragments_counted"] += 1


def count_chrom(task):
    """Worker: count one chromosome of an indexed BAM."""
    bam, chrom, n, ex, step, single_end, frag_len = task
    counts = {chrom: array("l", [0]) * n}
    stats = new_stats()
    count_stream(sam_lines(bam, chrom), counts, {chrom: ex}, step, single_end, frag_len, stats)
    return chrom, counts[chrom], stats


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True, help="filtered BAM ('-' = SAM text on stdin)")
    ap.add_argument("--chrom-sizes", required=True)
    ap.add_argument("--chrom-regex", default=r"^chr([0-9]+|[XY])$")
    ap.add_argument("--bin-size", type=int, default=50000)
    ap.add_argument("--step", type=int, default=10000)
    ap.add_argument("--exclude", action="append", default=[], help="BED of excluded regions (repeatable)")
    ap.add_argument("--max-excluded-frac", type=float, default=0.5)
    ap.add_argument("--single-end", action="store_true")
    ap.add_argument("--fragment-length", type=int, default=200)
    ap.add_argument("--jobs", type=int, default=1,
                    help="parallel per-chromosome workers (BAM must be indexed)")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    if a.bin_size % a.step:
        sys.exit("ERROR: --bin-size must be a multiple of --step")
    os.makedirs(a.outdir, exist_ok=True)

    sizes = read_chrom_sizes(a.chrom_sizes, a.chrom_regex)
    if not sizes:
        sys.exit("ERROR: no chromosomes match --chrom-regex %r" % a.chrom_regex)
    excl = read_exclusions(a.exclude, sizes)

    # sub-window counts
    nsub = {c: -(-L // a.step) for c, L in sizes.items()}
    counts = {c: array("l", [0]) * n for c, n in nsub.items()}

    stats = new_stats()
    if a.bam == "-" or a.jobs <= 1:
        # one stream over the whole file
        count_stream(sam_lines(a.bam), counts, excl, a.step, a.single_end,
                     a.fragment_length, stats)
    else:
        # one samtools+python worker per chromosome (largest first); needs a
        # coordinate-sorted, indexed BAM. Proper pairs never span chromosomes.
        if not os.path.exists(a.bam + ".bai") and not os.path.exists(a.bam[:-4] + ".bai"):
            sys.exit("ERROR: %s is not indexed (needed for --jobs > 1)" % a.bam)
        order = sorted(sizes, key=lambda c: -sizes[c])
        tasks = [(a.bam, c, nsub[c], excl[c], a.step, a.single_end, a.fragment_length)
                 for c in order]
        with multiprocessing.Pool(min(a.jobs, len(tasks))) as pool:
            for chrom, c, st in pool.imap_unordered(count_chrom, tasks):
                counts[chrom] = c
                for k, v in st.items():
                    stats[k] += v

    if stats["fragments_counted"] == 0:
        sys.exit("ERROR: no fragments counted - check filters, chromosome names and --single-end")

    # excluded bp per sub-window
    excl_bp = {}
    for chrom, L in sizes.items():
        s, e = excl[chrom]
        excl_bp[chrom] = array("l", (overlap_bp(s, e, i * a.step, min((i + 1) * a.step, L)) if s else 0
                                     for i in range(nsub[chrom])))

    per_bin = a.bin_size // a.step
    for offset in range(0, a.bin_size, a.step):
        base = "phase_%d" % offset
        n_bins = n_excl = 0
        with open(os.path.join(a.outdir, base + ".txt"), "w") as out, \
                open(os.path.join(a.outdir, base + ".excluded.bed"), "w") as xout:
            out.write("chrom\tstart\tend\tsignal\tbin.type\tbin.expr\n")
            for chrom, L in sizes.items():
                c, xb = counts[chrom], excl_bp[chrom]
                start = offset
                while start + a.bin_size <= L:
                    i0 = start // a.step
                    if sum(xb[i0:i0 + per_bin]) > a.max_excluded_frac * a.bin_size:
                        xout.write("%s\t%d\t%d\n" % (chrom, start, start + a.bin_size))
                        n_excl += 1
                    else:
                        out.write("%s\t%d\t%d\t%d\tintergenic\tNA\n" % (
                            chrom, start + 1, start + a.bin_size, sum(c[i0:i0 + per_bin])))
                        n_bins += 1
                    start += a.bin_size
        print("%s: %d bins written, %d excluded" % (base, n_bins, n_excl))

    with open(os.path.join(a.outdir, "chrom.sizes.used"), "w") as fh:
        for chrom, L in sizes.items():
            fh.write("%s\t%d\n" % (chrom, L))
    with open(os.path.join(a.outdir, "count_stats.tsv"), "w") as fh:
        for k, v in stats.items():
            fh.write("%s\t%d\n" % (k, v))
            print("%s\t%d" % (k, v))


if __name__ == "__main__":
    main()
