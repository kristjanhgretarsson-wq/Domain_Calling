#!/usr/bin/env bash
# ============================================================================
# config.sh
# Configuration for the histoneHMM broad-domain calling pipeline
# (filtered BAM -> phased 50 kb bins -> histoneHMM -> merged domains BED).
#
# Sourced by run_domain_calling.sh. Edit the values below for your system.
# ============================================================================

# ---- Conda environments -----------------------------------------------
# Main env: samtools and python3 (standard library only).
CONDA_ENV="BioChannelKristjan"
# R env: R with histoneHMM installed, e.g.
#   conda activate r_env
#   R -e 'devtools::install_github("matthiasheinig/histoneHMM")'
# Its Rscript is called by full path, so it does not need to be activated.
# Leave empty to use whatever Rscript is on PATH in CONDA_ENV.
R_CONDA_ENV="r_env"

# Path to histoneHMM_call_regions.R. Leave empty to auto-detect from the
# installed R package (system.file("bin", ..., package="histoneHMM")).
HISTONEHMM_SCRIPT=""

# ---- Exclusion regions (blacklist etc.), per genome -----------------------
# Fragments whose midpoint falls in these regions are dropped, and bins with
# more than MAX_EXCLUDED_FRAC of their length excluded are removed from the
# histoneHMM input (the HMM then treats their neighbours as adjacent).
# Space-separated list of BED files; extra tracks such as assembly gaps or
# low-mappability regions can be added here.
EXCLUDE_MM10="/home/ec2-user/Genomes/BlacklistBeds/mm10-blacklist.v2.bed"
EXCLUDE_HG38="/home/ec2-user/Genomes/BlacklistBeds/hg38-blacklistv2_chrM.bed"
EXCLUDE_T2T=""      # no blacklist for T2T-CHM13

# Chromosomes to analyse (regex on BAM header names). Default: autosomes + X/Y.
CHROM_REGEX='^chr([0-9]+|[XY])$'

# ---- Read filtering -------------------------------------------------------
MIN_MAPQ=10          # samtools view -q
# Duplicates: input BAMs from CutRun_Pipeline are duplicate-MARKED (cutrun) or
# duplicate-REMOVED (chip). REMOVE_DUPS=true drops flag 0x400 reads.
# Override per run with --keep-dups / --remove-dups.
REMOVE_DUPS=true
# Paired-end: one count per fragment (midpoint), both mates must pass filters.
# For single-end data run with --single-end; reads are shifted by
# FRAGMENT_LENGTH/2 towards their 3' end.
FRAGMENT_LENGTH=200

# ---- Binning ----------------------------------------------------------------
BIN_SIZE=50000       # histoneHMM bin size
STEP_SIZE=10000      # sliding step: BIN_SIZE/STEP_SIZE phase-shifted tilings
MAX_EXCLUDED_FRAC=0.5

# ---- histoneHMM -----------------------------------------------------------
TRAIN_CHROM=""       # e.g. "chr1" to fit the EM on one chromosome (faster); empty = all
PHASE_JOBS=5         # phases run in parallel (one R process each)

# ---- Domain post-processing ----------------------------------------------
POSTERIOR_CUTOFF=0.5 # bin is "enriched" if posterior(modified) > cutoff
MIN_SUPPORT=3        # 10 kb sub-window kept if >= this many phase bins call it
                     # (3 = majority of 5 phases, default; 1 = union of overlapping bins)
MAX_GAP=20000        # join neighbouring HMM domains if the gap is shorter than
                     # this (bp; gaps are multiples of STEP_SIZE, so 20000 joins
                     # 10 kb gaps only). 0 = never
MAX_BRIDGE=100000    # also join across gaps made only of excluded (blacklist)
                     # bins, up to this many bp (0 = never)
MIN_DOMAIN=20000     # discard domains shorter than this (bp)

# ---- Replicate consensus (--sampleFile) ----------------------------------
# A consensus domain covers regions that are in a domain in at least this
# many replicates of the same sample (capped at the number of replicates,
# so a sample with one replicate passes through). MAX_GAP and MIN_DOMAIN
# above also apply to the consensus.
CONSENSUS_MIN_REPS=2

# ---- Directories / parallelism ------------------------------------------
BAM_DIR="BamFiles"      # --sampleFile: bare BAM names are looked up here
OUT_DIR="DomainCalls"   # final BEDs go to $OUT_DIR/FinalDomains/
KEEP_FILTERED_BAM=false # true = keep <sample>.filtered.bam after a successful run
# Sized for a 48-core / 128 GB EC2 instance. Peak CPU use is roughly
# SAMPLE_JOBS x max(SAMTOOLS_THREADS, COUNT_JOBS); memory use is small
# (well under 1 GB per counting worker or histoneHMM job).
SAMPLE_JOBS=4        # samples processed at the same time (--jobs N overrides)
SAMTOOLS_THREADS=12  # threads for the samtools filter/index step, per sample
COUNT_JOBS=12        # per-chromosome counting workers, per sample
FILTERED_BAM_LEVEL=1 # BGZF level of the filtered BAM (1 = fastest, 6 = samtools default)
