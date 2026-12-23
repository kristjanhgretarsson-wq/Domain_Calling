#!/usr/bin/env bash
# ============================================================================
# run_domain_calling.sh
#
# Broad histone-domain calling (H3K9me3, H3K27me3, H3K36me2 ...) with
# histoneHMM, using phase-shifted 50 kb bins:
#
#   1. Filter BAM      samtools view: MAPQ >= MIN_MAPQ, proper pairs, no
#                      unmapped/secondary/supplementary/QC-fail (and no
#                      duplicates unless --keep-dups)
#   2. Count bins      scripts/count_bins.py: one count per fragment midpoint,
#                      blacklist fragments dropped; BIN_SIZE bins tiled
#                      BIN_SIZE/STEP_SIZE times, each tiling shifted by
#                      STEP_SIZE (50 kb bins, 10 kb steps -> 5 phases)
#   3. histoneHMM      histoneHMM_call_regions.R -p on each phase table
#                      (each phase is a valid non-overlapping tiling, so the
#                      HMM's independence assumption holds)
#   4. Merge domains   scripts/merge_domains.py: enriched bins from all phases
#                      are combined at 10 kb resolution, overlapping/adjacent
#                      bins are merged into domains, domains < MIN_DOMAIN
#                      are discarded -> FinalDomains/<sample>.domains.bed
#
# Usage (from the project root, e.g. the one holding BamFiles/):
#   /path/to/run_domain_calling.sh --genome mm10|hg38|t2t [options] \
#       sample1.bam [sample2.bam ...]
#   /path/to/run_domain_calling.sh --genome hg38 [options] --sampleFile samples.tsv
#
# Options:
#   --sampleFile FILE       tab-separated sample sheet with a header line and
#                           the columns  bam  sample  replicate  (any order;
#                           '#' lines ignored; a bare BAM file name is taken
#                           from BAM_DIR (BamFiles/), '.bam' optional; paths
#                           with '/' are used as given). Every BAM is processed as
#                           usual, then replicates with the same 'sample' are
#                           combined into $OUT_DIR/FinalDomains/Consensus/
#                           <sample>.consensus.bed (regions in domains in
#                           >= CONSENSUS_MIN_REPS replicates). Replaces BAMs
#                           on the command line.
#   --genome mm10|hg38|t2t  selects the exclusion BEDs (EXCLUDE_* in config)
#   --config FILE           config file (default: config.sh next to this script)
#   --keep-dups             keep duplicate-flagged reads (overrides REMOVE_DUPS)
#   --remove-dups           drop duplicate-flagged reads (overrides REMOVE_DUPS)
#   --single-end            single-end data (no proper-pair requirement)
#   --min-support N         override MIN_SUPPORT
#   --jobs N                samples processed in parallel (overrides SAMPLE_JOBS)
#   --outdir DIR            output folder (overrides OUT_DIR, default DomainCalls)
#   --force                 redo every step even if outputs exist
#
# Resume: rerunning skips every step whose output exists: a sample with a
# final BED is skipped entirely; existing bin counts mean no filtering is
# needed (so the deleted filtered BAM is not recreated); finished histoneHMM
# phases are reused.
#
# Final domains, all samples: $OUT_DIR/FinalDomains/<sample>.domains.bed
#   (BED6, score = 1000*mean posterior)
# Per sample, in $OUT_DIR/<sample>/:
#   <sample>.filtered.bam(.bai)   filtered reads, deleted after a successful
#                                 run unless KEEP_FILTERED_BAM=true
#   counts/phase_<offset>.txt     histoneHMM input tables
#   hmm/phase_<offset>-em-posterior.txt (+ histoneHMM's GFF/PDF output)
#   <sample>.domains.tsv          per-domain details
#   <sample>.posterior_10kb.bedGraph  mean posterior per 10 kb, for IGV
#   logs/                         per-step logs
# ============================================================================

set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${SCRIPT_DIR}/config.sh"
GENOME=""
DUPS_OVERRIDE=""
SINGLE_END=false
FORCE=false
MIN_SUPPORT_OVERRIDE=""
SAMPLE_JOBS_OVERRIDE=""
SAMPLE_FILE=""
OUT_DIR_OVERRIDE=""
BAMS=()

usage() { awk 'NR > 1 && /^#/ {sub(/^# ?/, ""); print; next} NR > 1 {exit}' "$0"; exit "${1:-0}"; }

while [[ $# -gt 0 ]]; do
    case "$1" in
        --genome)       GENOME="$2"; shift 2 ;;
        --config)       CONFIG_FILE="$2"; shift 2 ;;
        --keep-dups)    DUPS_OVERRIDE=false; shift ;;
        --remove-dups)  DUPS_OVERRIDE=true; shift ;;
        --single-end)   SINGLE_END=true; shift ;;
        --min-support)  MIN_SUPPORT_OVERRIDE="$2"; shift 2 ;;
        --jobs)         SAMPLE_JOBS_OVERRIDE="$2"; shift 2 ;;
        --sampleFile|--sample-file) SAMPLE_FILE="$2"; shift 2 ;;
        --outdir)       OUT_DIR_OVERRIDE="$2"; shift 2 ;;
        --force)        FORCE=true; shift ;;
        -h|--help)      usage 0 ;;
        -*)             echo "ERROR: unknown option $1" >&2; usage 1 ;;
        *)              BAMS+=("$1"); shift ;;
    esac
done

[[ -f "$CONFIG_FILE" ]] || { echo "ERROR: config file not found: $CONFIG_FILE" >&2; exit 1; }
# shellcheck source=config.sh
source "$CONFIG_FILE"

# ---------------------------------------------------------------------------
# Sample sheet (--sampleFile): bam, sample, replicate
# ---------------------------------------------------------------------------
REP_KEYS=()            # BAM basenames (without .bam), in sheet order
SAMPLE_GROUPS=()       # unique sample names, in sheet order
declare -A REP_SAMPLE REP_NUM SEEN_REP SEEN_GROUP
if [[ -n "$SAMPLE_FILE" ]]; then
    [[ -f "$SAMPLE_FILE" ]] || { echo "ERROR: sample file not found: $SAMPLE_FILE" >&2; exit 1; }
    [[ ${#BAMS[@]} -eq 0 ]] || { echo "ERROR: give BAMs either on the command line or in --sampleFile, not both" >&2; exit 1; }
    # awk: find the bam/sample/replicate columns from the header (any order,
    # case-insensitive), strip Windows line endings, emit bam<TAB>sample<TAB>rep
    SHEET="$(awk -F'\t' '
        { sub(/\r$/, "") }
        /^[[:space:]]*(#|$)/ { next }
        !hdr {
            for (i = 1; i <= NF; i++) {
                h = tolower($i); gsub(/^[ \t]+|[ \t]+$/, "", h)
                if (h == "bam" || h == "bamfile" || h == "bam_file") cb = i
                else if (h == "sample" || h == "sample_name" || h == "samplename") cs = i
                else if (h == "replicate" || h == "rep") cr = i
            }
            if (!cb || !cs || !cr) { print "ERROR: header must contain the columns bam, sample, replicate" > "/dev/stderr"; exit 2 }
            hdr = 1; next
        }
        { b = $cb; s = $cs; r = $cr
          gsub(/^[ \t]+|[ \t]+$/, "", b); gsub(/^[ \t]+|[ \t]+$/, "", s); gsub(/^[ \t]+|[ \t]+$/, "", r)
          if (b == "" || s == "" || r == "") { printf "ERROR: line %d: empty bam, sample or replicate\n", NR > "/dev/stderr"; exit 2 }
          print b "\t" s "\t" r }
    ' "$SAMPLE_FILE")" || exit 1
    while IFS=$'\t' read -r s_bam s_sample s_rep; do
        [[ -n "$s_bam" ]] || continue
        # a bare file name (no '/') is looked up in BAM_DIR; '.bam' may be left off
        [[ "$s_bam" == */* ]] || s_bam="${BAM_DIR:-BamFiles}/${s_bam}"
        [[ "$s_bam" == *.bam ]] || s_bam="${s_bam}.bam"
        [[ -f "$s_bam" ]] || { echo "ERROR: $SAMPLE_FILE: BAM not found: $s_bam" >&2; exit 1; }
        [[ "$s_sample" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "ERROR: $SAMPLE_FILE: sample name '$s_sample' may only use letters, digits, '.', '_' and '-'" >&2; exit 1; }
        key="$(basename "$s_bam" .bam)"
        [[ -z "${REP_SAMPLE[$key]+x}" ]] || { echo "ERROR: $SAMPLE_FILE: BAM name '$key' appears twice (output folders are named after the BAM file)" >&2; exit 1; }
        [[ -z "${SEEN_REP[$s_sample/$s_rep]+x}" ]] || { echo "ERROR: $SAMPLE_FILE: sample '$s_sample' has replicate '$s_rep' twice" >&2; exit 1; }
        SEEN_REP[$s_sample/$s_rep]=1
        if [[ -z "${SEEN_GROUP[$s_sample]+x}" ]]; then SEEN_GROUP[$s_sample]=1; SAMPLE_GROUPS+=("$s_sample"); fi
        REP_SAMPLE[$key]="$s_sample"; REP_NUM[$key]="$s_rep"
        REP_KEYS+=("$key"); BAMS+=("$s_bam")
    done <<< "$SHEET"
    [[ ${#BAMS[@]} -gt 0 ]] || { echo "ERROR: $SAMPLE_FILE lists no BAM files" >&2; exit 1; }
fi

[[ ${#BAMS[@]} -gt 0 ]] || { echo "ERROR: no BAM files given" >&2; usage 1; }
[[ -n "$DUPS_OVERRIDE" ]] && REMOVE_DUPS="$DUPS_OVERRIDE"
[[ -n "$MIN_SUPPORT_OVERRIDE" ]] && MIN_SUPPORT="$MIN_SUPPORT_OVERRIDE"
[[ -n "$SAMPLE_JOBS_OVERRIDE" ]] && SAMPLE_JOBS="$SAMPLE_JOBS_OVERRIDE"
if [[ -n "$OUT_DIR_OVERRIDE" ]]; then OUT_DIR="${OUT_DIR_OVERRIDE%/}"; fi
[[ -n "${OUT_DIR:-}" ]] || OUT_DIR="DomainCalls"
# defaults for configs written before these settings existed
SAMPLE_JOBS="${SAMPLE_JOBS:-1}"; COUNT_JOBS="${COUNT_JOBS:-1}"; FILTERED_BAM_LEVEL="${FILTERED_BAM_LEVEL:-6}"

case "$GENOME" in
    mm10) EXCLUDE="$EXCLUDE_MM10" ;;
    hg38) EXCLUDE="$EXCLUDE_HG38" ;;
    t2t)  EXCLUDE="$EXCLUDE_T2T" ;;
    *)    echo "ERROR: --genome must be mm10, hg38 or t2t" >&2; exit 1 ;;
esac

if (( BIN_SIZE % STEP_SIZE != 0 )); then
    echo "ERROR: BIN_SIZE ($BIN_SIZE) must be a multiple of STEP_SIZE ($STEP_SIZE)" >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Environment
# ---------------------------------------------------------------------------
if [[ -n "${CONDA_ENV:-}" ]]; then
    CONDA_BASE="$(conda info --base 2>/dev/null)"
    [[ -n "$CONDA_BASE" ]] || { echo "ERROR: could not locate conda. Is conda on PATH?" >&2; exit 1; }
    # shellcheck disable=SC1091
    source "${CONDA_BASE}/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || { echo "ERROR: failed to activate conda env '$CONDA_ENV'" >&2; exit 1; }
fi

for cmd in samtools python3; do
    command -v "$cmd" >/dev/null || { echo "ERROR: '$cmd' not found on PATH (conda env: ${CONDA_ENV:-none})" >&2; exit 1; }
done

# Rscript: from the separate R env (R_CONDA_ENV) if set, else from PATH
if [[ -n "${R_CONDA_ENV:-}" ]]; then
    R_ENV_PREFIX="$(conda env list 2>/dev/null | awk -v e="$R_CONDA_ENV" '$1==e {print $NF}')"
    [[ -n "$R_ENV_PREFIX" ]] || { echo "ERROR: conda env '$R_CONDA_ENV' (R_CONDA_ENV) not found in 'conda env list'" >&2; exit 1; }
    RSCRIPT="${R_ENV_PREFIX}/bin/Rscript"
else
    RSCRIPT="$(command -v Rscript)"
fi
[[ -x "$RSCRIPT" ]] || { echo "ERROR: Rscript not found (${RSCRIPT:-not on PATH}); check R_CONDA_ENV in config" >&2; exit 1; }

if [[ -z "$HISTONEHMM_SCRIPT" ]]; then
    HISTONEHMM_SCRIPT="$("$RSCRIPT" -e 'cat(system.file("bin", "histoneHMM_call_regions.R", package="histoneHMM"))' 2>/dev/null)"
fi
[[ -f "$HISTONEHMM_SCRIPT" ]] || { echo "ERROR: histoneHMM_call_regions.R not found via $RSCRIPT (install histoneHMM in ${R_CONDA_ENV:-that R} or set HISTONEHMM_SCRIPT in config)" >&2; exit 1; }
HISTONEHMM_SCRIPT="$(cd "$(dirname "$HISTONEHMM_SCRIPT")" && pwd)/$(basename "$HISTONEHMM_SCRIPT")"   # the jobs run in hmm/
# runs that script with a fix for samples without empty bins
HISTONEHMM_WRAPPER="${SCRIPT_DIR}/scripts/histoneHMM_call_regions_fixed.R"
[[ -f "$HISTONEHMM_WRAPPER" ]] || { echo "ERROR: $HISTONEHMM_WRAPPER not found (copy the whole Domain_Calling folder)" >&2; exit 1; }

EXCLUDE_ARGS=()
for bed in $EXCLUDE; do
    [[ -f "$bed" ]] || { echo "ERROR: exclusion BED not found: $bed" >&2; exit 1; }
    EXCLUDE_ARGS+=(--exclude "$bed")
done

FINAL_DIR="${OUT_DIR}/FinalDomains"
mkdir -p "$OUT_DIR" "$FINAL_DIR"
PIPELINE_LOG="${OUT_DIR}/domain_calling.log"
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$PIPELINE_LOG"; }

# Ctrl-C / kill: stop every job this run started. Without this, background
# sample jobs keep running after Ctrl-C (non-interactive bash makes background
# jobs ignore SIGINT) and collide with the next run.
# kill_tree PID: TERM a process and all its descendants (children first)
kill_tree() {
    local child
    for child in $(pgrep -P "$1" 2>/dev/null); do kill_tree "$child"; done
    kill -TERM "$1" 2>/dev/null
}
on_interrupt() {
    trap - INT TERM
    log "=== Interrupted: stopping all running jobs of this run"
    local child
    for child in $(pgrep -P $$ 2>/dev/null); do kill_tree "$child"; done
    exit 130
}
trap on_interrupt INT TERM

log "=== Domain calling started: genome=$GENOME bins=${BIN_SIZE}/${STEP_SIZE} MAPQ>=${MIN_MAPQ} remove_dups=${REMOVE_DUPS} single_end=${SINGLE_END} min_support=${MIN_SUPPORT} max_gap=${MAX_GAP:-20000} min_domain=${MIN_DOMAIN}"
log "Rscript: $RSCRIPT"
log "histoneHMM script: $HISTONEHMM_SCRIPT"
log "Exclusion BEDs: ${EXCLUDE:-none}"

# needs_run OUTPUT: true if the step has to (re)run
needs_run() { [[ "$FORCE" == true || ! -s "$1" ]]; }

FAILED=()

process_sample() {
    local bam="$1"
    local sample; sample="$(basename "$bam" .bam)"
    local sdir="${OUT_DIR}/${sample}"
    local logdir="${sdir}/logs"
    if ! mkdir -p "$sdir/counts" "$sdir/hmm" "$logdir" 2>"${OUT_DIR}/.mkdir_${sample}.err"; then
        log "ERROR [$sample]: cannot create $sdir: $(cat "${OUT_DIR}/.mkdir_${sample}.err") (check 'df -h ${OUT_DIR}')"
        return 1
    fi
    rm -f "${OUT_DIR}/.mkdir_${sample}.err"

    local filtered="${sdir}/${sample}.filtered.bam"
    local final_bed="${FINAL_DIR}/${sample}.domains.bed"

    # Resume: every step is skipped when its output exists (unless --force).
    #   final BED in FinalDomains/      -> whole sample done
    #   counts/count_stats.tsv          -> filtering + counting done (the
    #                                      filtered BAM is not needed again)
    #   hmm/phase_*-em-posterior.txt    -> that histoneHMM phase done
    if ! needs_run "$final_bed"; then
        log "[$sample] final domains exist (${final_bed}), skipping sample"
        if [[ "${KEEP_FILTERED_BAM:-false}" != true && -e "$filtered" ]]; then
            rm -f "$filtered" "${filtered}.bai"
            log "[$sample] removed leftover filtered BAM"
        fi
        return 0
    fi

    [[ -f "$bam" ]] || { log "ERROR [$sample]: BAM not found: $bam"; return 1; }

    # chromosome sizes from the input BAM header (same as the filtered BAM's)
    local sizes="${sdir}/chrom.sizes"
    if needs_run "$sizes"; then
        samtools view -H "$bam" | awk -F'\t' '$1=="@SQ"{n="";l="";for(i=2;i<=NF;i++){if($i~/^SN:/)n=substr($i,4);if($i~/^LN:/)l=substr($i,4)}print n"\t"l}' > "$sizes"
    fi
    local counts_done=false
    needs_run "${sdir}/counts/count_stats.tsv" || counts_done=true

    # ---- 1. Filter -----------------------------------------------------
    # 0x4 unmapped, 0x100 secondary, 0x200 QC-fail, 0x800 supplementary,
    # (+0x8 mate unmapped for PE), (+0x400 duplicate if REMOVE_DUPS)
    local exclude_flags=$((0x4 | 0x100 | 0x200 | 0x800))
    local include_flags=0
    if [[ "$SINGLE_END" == false ]]; then
        exclude_flags=$((exclude_flags | 0x8))
        include_flags=$((0x1 | 0x2))
    fi
    [[ "$REMOVE_DUPS" == true ]] && exclude_flags=$((exclude_flags | 0x400))

    local flagstat_pid=""
    # The .bai is moved into place last, so it marks a complete filtered BAM
    # (a run killed mid-filter leaves only *.tmp files, which are redone).
    if [[ "$counts_done" == true ]]; then
        log "[$sample] 1/4 bin counts exist, filtering not needed, skipping"
    elif needs_run "${filtered}.bai"; then
        log "[$sample] 1/4 filtering (-q $MIN_MAPQ -f $include_flags -F $exclude_flags, ${SAMTOOLS_THREADS} threads)"
        if [[ "$REMOVE_DUPS" == true ]]; then
            # quick duplicate-marking check: markdup in the header (instant),
            # otherwise look for the first duplicate-flagged read
            if ! samtools view -H "$bam" | grep -qiE 'markdup|MarkDuplicates'; then
                if [[ "$(samtools view -@ "$SAMTOOLS_THREADS" -f 0x400 "$bam" 2>/dev/null | head -n 1 | wc -l)" -eq 0 ]]; then
                    log "WARNING [$sample]: input BAM has no duplicate-flagged reads; duplicates cannot be removed (run markdup first if needed)"
                fi
            fi
        fi
        # one pass over the input; fast BGZF level for this intermediate BAM
        local tmp_bam="${filtered%.bam}.tmp.bam"
        rm -f "$filtered" "${filtered}.bai" "$tmp_bam" "${tmp_bam}.bai"
        if ! samtools view -@ "$SAMTOOLS_THREADS" --output-fmt "bam,level=${FILTERED_BAM_LEVEL}" \
                -q "$MIN_MAPQ" -f "$include_flags" -F "$exclude_flags" \
                -o "$tmp_bam" "$bam" 2> "${logdir}/filter.log" \
            || ! samtools index -@ "$SAMTOOLS_THREADS" "$tmp_bam" "${tmp_bam}.bai" 2>> "${logdir}/filter.log" \
            || ! mv "$tmp_bam" "$filtered" || ! mv "${tmp_bam}.bai" "${filtered}.bai"; then
            if [[ -d "$logdir" ]]; then
                log "ERROR [$sample]: filtering failed - see ${logdir}/filter.log"
            else
                log "ERROR [$sample]: filtering failed: $logdir disappeared during the run (another run using the same OUT_DIR, or the folder was removed)"
            fi
            rm -f "$filtered" "${filtered}.bai" "$tmp_bam" "${tmp_bam}.bai"
            return 1
        fi
        # QC stats on the filtered BAM, in the background while counting runs
        samtools flagstat -@ 2 "$filtered" > "${logdir}/filtered.flagstat" 2>&1 &
        flagstat_pid=$!
    else
        log "[$sample] 1/4 filtered BAM exists, skipping"
    fi

    [[ -d "$logdir" ]] || { log "ERROR [$sample]: $logdir disappeared during the run (another run using the same OUT_DIR, or the folder was removed)"; return 1; }

    # ---- 2. Count phased bins -----------------------------------------
    # count_stats.tsv is written last by count_bins.py: it marks complete counts
    if [[ "$counts_done" == false ]]; then
        rm -f "${sdir}/counts/count_stats.tsv"
        log "[$sample] 2/4 counting fragments into ${BIN_SIZE} bp bins, ${STEP_SIZE} bp phases"
        local se_args=()
        [[ "$SINGLE_END" == true ]] && se_args=(--single-end --fragment-length "$FRAGMENT_LENGTH")
        if ! python3 "${SCRIPT_DIR}/scripts/count_bins.py" \
                --bam "$filtered" --chrom-sizes "$sizes" --chrom-regex "$CHROM_REGEX" \
                --bin-size "$BIN_SIZE" --step "$STEP_SIZE" \
                --max-excluded-frac "$MAX_EXCLUDED_FRAC" ${EXCLUDE_ARGS[@]+"${EXCLUDE_ARGS[@]}"} ${se_args[@]+"${se_args[@]}"} \
                --jobs "$COUNT_JOBS" --outdir "${sdir}/counts" \
                > "${logdir}/count_bins.log" 2>&1; then
            log "ERROR [$sample]: bin counting failed - see ${logdir}/count_bins.log"
            rm -f "${sdir}"/counts/phase_*.txt "${sdir}/counts/count_stats.tsv"
            return 1
        fi
        # new counts: histoneHMM results from older counts are stale
        rm -f "${sdir}"/hmm/*-em-posterior.txt "${sdir}"/hmm/*-zinba-params-em.txt
    else
        log "[$sample] 2/4 bin counts exist, skipping"
    fi
    [[ -n "$flagstat_pid" ]] && wait "$flagstat_pid"

    # ---- 3. histoneHMM per phase --------------------------------------
    log "[$sample] 3/4 histoneHMM on $((BIN_SIZE / STEP_SIZE)) phases (${PHASE_JOBS} in parallel)"
    local train_args=()
    [[ -n "$TRAIN_CHROM" ]] && train_args=(-t "$TRAIN_CHROM")
    local posteriors=() pids=() names=() offset rc=0 next_wait=0
    # wait_next: wait for the oldest still-unwaited job and record failure
    wait_next() {
        if ! wait "${pids[$next_wait]}"; then
            log "ERROR [$sample]: histoneHMM failed for ${names[$next_wait]} - see ${logdir}/histoneHMM_${names[$next_wait]}.log"
            rc=1
        fi
        next_wait=$((next_wait + 1))
    }
    for (( offset = 0; offset < BIN_SIZE; offset += STEP_SIZE )); do
        local name="phase_${offset}"
        local prefix="${sdir}/hmm/${name}"
        local post="${prefix}-em-posterior.txt"
        posteriors+=("$post")
        if needs_run "$post"; then
            # histoneHMM reuses cached posterior/param files; clear them on rerun
            rm -f "${prefix}"-em-posterior.txt "${prefix}"-zinba-params-em.txt
            # histoneHMM derives output names from "<prefix>.txt", so give it
            # the table under that name
            cp "${sdir}/counts/${name}.txt" "${prefix}.txt"
            ( cd "${sdir}/hmm" && HISTONEHMM_SCRIPT="$HISTONEHMM_SCRIPT" "$RSCRIPT" "$HISTONEHMM_WRAPPER" -c "../chrom.sizes" -b "$BIN_SIZE" \
                  -p "${name}.txt" -o "$name" ${train_args[@]+"${train_args[@]}"} ) \
                > "${logdir}/histoneHMM_${name}.log" 2>&1 &
            pids+=($!); names+=("$name")
            # throttle to PHASE_JOBS concurrent jobs
            (( ${#pids[@]} - next_wait >= PHASE_JOBS )) && wait_next
        fi
    done
    while (( next_wait < ${#pids[@]} )); do wait_next; done
    for post in "${posteriors[@]}"; do
        [[ -s "$post" ]] || { log "ERROR [$sample]: missing posterior file $post"; rc=1; }
    done
    (( rc == 0 )) || return 1

    # ---- 4. Merge into domains ----------------------------------------
    log "[$sample] 4/4 merging enriched bins into domains (posterior > ${POSTERIOR_CUTOFF}, support >= ${MIN_SUPPORT}, gaps < ${MAX_GAP:-20000} bp joined, >= ${MIN_DOMAIN} bp)"
    if ! python3 "${SCRIPT_DIR}/scripts/merge_domains.py" \
            --posteriors "${posteriors[@]}" --chrom-sizes "$sizes" --name "$sample" \
            --bin-size "$BIN_SIZE" --step "$STEP_SIZE" --cutoff "$POSTERIOR_CUTOFF" \
            --min-support "$MIN_SUPPORT" --max-gap "${MAX_GAP:-20000}" --max-bridge "$MAX_BRIDGE" --min-length "$MIN_DOMAIN" \
            --out-bed "${final_bed}.tmp" --out-tsv "${sdir}/${sample}.domains.tsv" \
            --out-bedgraph "${sdir}/${sample}.posterior_10kb.bedGraph" \
            > "${logdir}/merge_domains.log" 2>&1 \
        || ! mv "${final_bed}.tmp" "$final_bed"; then
        log "ERROR [$sample]: domain merging failed - see ${logdir}/merge_domains.log"
        rm -f "${final_bed}.tmp"
        return 1
    fi
    log "[$sample] done: $(tail -n 1 "${logdir}/merge_domains.log") -> ${final_bed}"

    # ---- Cleanup ---------------------------------------------------------
    if [[ "${KEEP_FILTERED_BAM:-false}" != true && -e "$filtered" ]]; then
        rm -f "$filtered" "${filtered}.bai"
        log "[$sample] removed filtered BAM (set KEEP_FILTERED_BAM=true to keep it)"
    fi
}

# Run up to SAMPLE_JOBS samples at once, each in its own subshell.
log "Parallelism: ${SAMPLE_JOBS} samples at once; per sample ${SAMTOOLS_THREADS} samtools threads, ${COUNT_JOBS} counting workers, ${PHASE_JOBS} histoneHMM jobs"
SPIDS=(); SNAMES=(); SWAIT=0
wait_sample() {
    wait "${SPIDS[$SWAIT]}" || FAILED+=("${SNAMES[$SWAIT]}")
    SWAIT=$((SWAIT + 1))
}
for bam in "${BAMS[@]}"; do
    process_sample "$bam" &
    SPIDS+=($!); SNAMES+=("$(basename "$bam" .bam)")
    (( ${#SPIDS[@]} - SWAIT >= SAMPLE_JOBS )) && wait_sample
done
while (( SWAIT < ${#SPIDS[@]} )); do wait_sample; done

# ---------------------------------------------------------------------------
# Consensus across replicates (--sampleFile only)
# ---------------------------------------------------------------------------
if [[ -n "$SAMPLE_FILE" ]]; then
    CONS_DIR="${FINAL_DIR}/Consensus"
    mkdir -p "${CONS_DIR}/logs"
    CONSENSUS_MIN_REPS="${CONSENSUS_MIN_REPS:-2}"
    log "Consensus: regions in domains in >= ${CONSENSUS_MIN_REPS} replicates (capped at the number of replicates), gaps < ${MAX_GAP:-20000} bp joined, >= ${MIN_DOMAIN} bp"
    for grp in "${SAMPLE_GROUPS[@]}"; do
        beds=(); labels=(); missing=()
        for key in "${REP_KEYS[@]}"; do
            [[ "${REP_SAMPLE[$key]}" == "$grp" ]] || continue
            rep="${REP_NUM[$key]}"
            [[ "$rep" =~ ^[0-9]+$ ]] && rep="rep${rep}"
            if [[ -s "${FINAL_DIR}/${key}.domains.bed" ]]; then
                beds+=("${FINAL_DIR}/${key}.domains.bed"); labels+=("$rep")
            else
                missing+=("$key")
            fi
        done
        if [[ ${#missing[@]} -gt 0 ]]; then
            log "ERROR [consensus ${grp}]: skipped, no domain BED for replicate(s): ${missing[*]}"
            FAILED+=("consensus:${grp}")
            continue
        fi
        out="${CONS_DIR}/${grp}.consensus.bed"
        # up to date = exists and newer than every replicate BED
        up_to_date=false
        if [[ "$FORCE" != true && -s "$out" ]]; then
            up_to_date=true
            for b in "${beds[@]}"; do [[ "$b" -nt "$out" ]] && up_to_date=false; done
        fi
        if [[ "$up_to_date" == true ]]; then
            log "[consensus ${grp}] up to date, skipping"
            continue
        fi
        [[ ${#beds[@]} -eq 1 ]] && log "WARNING [consensus ${grp}]: only one replicate; consensus = that replicate's domains"
        if python3 "${SCRIPT_DIR}/scripts/consensus_domains.py" \
                --beds "${beds[@]}" --labels "${labels[@]}" --name "$grp" \
                --min-reps "$CONSENSUS_MIN_REPS" --max-gap "${MAX_GAP:-20000}" --min-length "$MIN_DOMAIN" \
                --out-bed "${out}.tmp" --out-tsv "${CONS_DIR}/${grp}.consensus.tsv" \
                > "${CONS_DIR}/logs/${grp}.log" 2>&1 \
            && mv "${out}.tmp" "$out"; then
            log "[consensus ${grp}] ${#beds[@]} replicates (${labels[*]}): $(tail -n 1 "${CONS_DIR}/logs/${grp}.log") -> ${out}"
        else
            log "ERROR [consensus ${grp}]: failed - see ${CONS_DIR}/logs/${grp}.log"
            rm -f "${out}.tmp"
            FAILED+=("consensus:${grp}")
        fi
    done
fi

if [[ ${#FAILED[@]} -gt 0 ]]; then
    log "=== Finished with failures: ${FAILED[*]}"
    exit 1
fi
log "=== Domain calling finished: ${#BAMS[@]} sample(s) -> ${FINAL_DIR}/<sample>.domains.bed"
if [[ -n "$SAMPLE_FILE" ]]; then
    log "    consensus per sample -> ${FINAL_DIR}/Consensus/<sample>.consensus.bed"
fi
exit 0
