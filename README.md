# Domain_Calling: broad histone domains with histoneHMM

Calls large domains (hundreds of kb) for marks such as H3K9me3, H3K27me3 and
H3K36me2 from ChIP-seq or CUT&RUN BAMs (e.g. `*_NoDupSorted_BowT.bam` from
`CutRun_Pipeline`). Output: one BED per sample, all collected in
`DomainCalls/FinalDomains/`.

```
BAM ──filter──▶ filtered.bam ──count──▶ 5 phase tables ──histoneHMM──▶ 5 posterior tables ──merge──▶ domains.bed
                (MAPQ, flags,           (50 kb bins, offsets            (one HMM per phase)          (10 kb resolution,
                 dups)                   0/10/20/30/40 kb)                                            >= 20 kb kept) 
```

## Usage
```bash
cd /path/to/project_root
/path/to/Domain_Calling/run_domain_calling.sh --genome hg38 BamFiles/*_NoDupSorted_BowT.bam
# options: --keep-dups | --remove-dups, --single-end, --min-support N, --jobs N,
#          --outdir DIR (default DomainCalls), --sampleFile FILE, --config FILE, --force
```
Requirements:
- `CONDA_ENV` (BioChannelKristjan): samtools, python3 (standard library only)
- `R_CONDA_ENV` (r_env): R with histoneHMM. Its `Rscript` is called by full
  path, so the env does not need to be activated. Install with:  ```bash
  conda activate r_env
  R -e 'devtools::install_github("matthiasheinig/histoneHMM")'
  ```
All parameters are in [config.sh](config.sh).

**Replicates (`--sampleFile`)**: instead of listing BAMs, give a
tab-separated sample sheet (see [samples.example.tsv](samples.example.tsv))
with the columns `bam`, `sample`, `replicate`. A bare BAM file name is
looked up in `BamFiles/` (`BAM_DIR`), and `.bam` may be left off:
```bash
/path/to/Domain_Calling/run_domain_calling.sh --genome hg38 --sampleFile samples.tsv
```
Each BAM is processed as usual (its own BED in `FinalDomains/`). Then the
replicates of each `sample` are combined into
`FinalDomains/Consensus/<sample>.consensus.bed`: regions that are in a
domain in at least `CONSENSUS_MIN_REPS` (2) replicates, with gaps < `MAX_GAP`
joined and consensus domains < `MIN_DOMAIN` dropped. The matching `.tsv`
lists each consensus domain's replicate support and which replicates overlap
it. A consensus is skipped if any of its replicates failed, and is redone
when a replicate BED is newer than it.

**Rerunning** skips every step whose output already exists, so an
interrupted or partly failed run continues where it stopped:
- a sample with `FinalDomains/<sample>.domains.bed` is skipped entirely
- existing bin counts (`counts/count_stats.tsv`) mean filtering and
  counting are skipped, even though the filtered BAM has been deleted
- finished histoneHMM phases are reused

`--force` redoes everything. To redo a single sample, delete its BED in
`FinalDomains/` (merge step only) or its `counts/` folder (from filtering on).

## Parallelism
Defaults in `config.sh` are sized for a 48-core / 128 GB instance:

| setting | default | what runs in parallel |
|---|---|---|
| `SAMPLE_JOBS` (`--jobs N`) | 4 | whole samples at once |
| `SAMTOOLS_THREADS` | 12 | samtools filter + index threads, per sample |
| `COUNT_JOBS` | 12 | per-chromosome counting workers, per sample |
| `PHASE_JOBS` | 5 | histoneHMM phases, per sample |
| `FILTERED_BAM_LEVEL` | 1 | fast compression of the filtered BAM |

The filter step reads the input BAM once (the duplicate-marking check uses
the BAM header). `flagstat` of the filtered BAM runs in the background.

## Steps
1. **Filter** (`samtools view`): MAPQ ≥ `MIN_MAPQ` (10), proper pairs, drops
   unmapped / mate-unmapped / secondary / supplementary / QC-fail reads, and
   duplicates when `REMOVE_DUPS=true`. histoneHMM itself does none of this:
   its BAM reader counts every alignment's position and ignores the flags.
2. **Count** ([scripts/count_bins.py](scripts/count_bins.py)): one count per
   fragment at its midpoint. Both mates must have passed the filter.
   Fragments whose midpoint falls in the blacklist are dropped. Counts go into
   10 kb sub-windows, and 50 kb bins are summed from these, five times, each
   tiling shifted by 10 kb. Bins that are > 50 % blacklisted are removed from
   the table.
3. **histoneHMM** (`histoneHMM_call_regions.R -p`, through a small wrapper, see
   *Samples without empty bins* below), run once per phase. Every
   phase is an ordinary non-overlapping 50 kb tiling. This is why the sliding
   window is done as five separate tilings rather than one overlapping series:
   overlapping bins share 80 % of their reads, which breaks the HMM's
   independence assumption and distorts the EM fit.
4. **Merge** ([scripts/merge_domains.py](scripts/merge_domains.py)): a bin is
   enriched if posterior(modified) > 0.5. Each 10 kb sub-window counts how many
   enriched phase bins cover it. Sub-windows with support ≥ `MIN_SUPPORT` are
   joined into domains, so overlapping or touching enriched bins merge.
   Neighbouring domains with a gap < `MAX_GAP` (20 kb) are joined; with
   10 kb steps that means 10 kb gaps. Domains separated only by
   blacklist-removed bins (≤ `MAX_BRIDGE`) are also joined. Domains < 20 kb
   (`MIN_DOMAIN`) are discarded.

## Output
| file | content |
|---|---|
| `DomainCalls/FinalDomains/<sample>.domains.bed` | **final domains**, BED6; score = 1000 × mean posterior |
| `DomainCalls/<sample>/<sample>.domains.tsv` | length, mean posterior, mean phase support, bridged and merged gap bp |
| `DomainCalls/<sample>/<sample>.posterior_10kb.bedGraph` | mean posterior per 10 kb, for IGV |
| `DomainCalls/<sample>/<sample>.filtered.bam` | filtered reads; deleted after a successful run unless `KEEP_FILTERED_BAM=true` |
| `counts/`, `hmm/`, `logs/` | intermediate tables, histoneHMM output (fit PDFs), logs |

## Notes and choices
- **`MIN_SUPPORT`**: 3 (default) requires a majority of the five phases to
  call a 10 kb window enriched. This gives edges at ~10 kb accuracy; in
  simulated data it recovered the true domains to within 10 kb. 1
  (`--min-support 1`) takes the union of all enriched 50 kb bins instead.
  That widens every domain edge by up to 40 kb.
- **Small domains**: 50 kb bins cannot resolve features much below ~30 kb, so
  domains near the 20 kb minimum are a few 10 kb windows where at least
  three phases agree. Treat them with caution.
- **No input/IgG**: histoneHMM is a single-sample model. It does not correct for
  copy-number changes or mappability.
- **Duplicates**: `CutRun_Pipeline --assay cutrun` keeps duplicates marked and
  `--assay chip` removes them. This pipeline removes flagged duplicates by
  default; use `--keep-dups` to keep them.
- **H3K9me3 / repeats**: MAPQ filtering empties repeat-rich regions, which then
  look unmodified. Add low-mappability or assembly-gap BEDs to `EXCLUDE_*` so
  those bins are removed (and bridged) rather than called as depleted.
- **Samples without empty bins**: histoneHMM stops with `missing value where
  TRUE/FALSE needed` when no 50 kb bin has a count of 0, which happens with deep
  data on a gapless genome (T2T) when MAPQ 0 reads are kept.
  [scripts/histoneHMM_call_regions_fixed.R](scripts/histoneHMM_call_regions_fixed.R)
  runs histoneHMM with this fixed (the share of empty bins is set to 0 instead
  of NaN). The installed package is not changed, and samples with empty bins
  give the same result as before.
- histoneHMM labels its states the opposite way round: the modified state is the
  column `lowly.expressed`. That is the column histoneHMM itself calls regions
  on, and the one used here.
