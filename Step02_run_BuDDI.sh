#!/bin/bash
# BuDDI Step02 - run BuDDI.py on SLURM, one array task per batch, then merge.
#
#   bash Step02_run_BuDDI.sh RUN_DIR           submit all batches + a merge job that waits for them
#   bash Step02_run_BuDDI.sh RUN_DIR merge     submit only the merge (e.g. after re-running a failed batch)
#   bash Step02_run_BuDDI.sh RUN_DIR 2         submit only array task 2 (re-run one batch)
#
# RUN_DIR is the run folder written by Step01_setup.py. This same file is also the job script:
# run with bash it submits itself; under SLURM it does the work. Do not sbatch it directly.
#
# Site-specific sbatch options (email, account, QOS, ...) go in site.conf next to this script
# (see site.conf.example; site.conf is git-ignored). CPUs, memory, time and partition come from Step01.
set -euo pipefail

RUN_DIR="${1:?usage: bash Step02_run_BuDDI.sh RUN_DIR [merge|TASK]}"
MODE="${2:-all}"
RUN_DIR="$(cd "$RUN_DIR" && pwd)"
CFG="$RUN_DIR/config"
[[ -f "$CFG/settings.sh" && -f "$CFG/tasks.tsv" ]] || { echo "No Step01 configuration in $CFG" >&2; exit 1; }
source "$CFG/settings.sh"

# ------------------------------------------------------------------ submit (not inside a SLURM job)
if [[ -z "${SLURM_JOB_ID:-}" ]]; then
    # refuse to run if the frozen key (IDs, pixel sizes, modes) was edited after Step01
    [[ "$(md5sum < "$CFG/key.tsv" | cut -d' ' -f1)" == "$KEY_MD5" ]] || { echo "config/key.tsv changed since Step01 - re-run Step01" >&2; exit 1; }
    "$PYTHON" "$BUDDI_PY" --help > /dev/null \
        || { echo "BuDDI.py does not start with $PYTHON - is the environment installed? (see README)" >&2; exit 1; }
    SELF="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"
    SITE_SBATCH_OPTS=()
    SITE_CONF="${BUDDI_SITE_CONF:-$(dirname "$SELF")/site.conf}"
    [[ -f "$SITE_CONF" ]] && { source "$SITE_CONF"; echo "Using site options from $SITE_CONF"; }
    opts=(--parsable --nodes=1 --ntasks=1 "${SITE_SBATCH_OPTS[@]}")
    [[ -n "$PARTITION" ]] && opts+=(--partition "$PARTITION")
    mkdir -p "$RUN_DIR/logs"
    dep=()
    if [[ "$MODE" != merge ]]; then
        array="1-$N_TASKS"; [[ "$MODE" =~ ^[0-9]+$ ]] && array="$MODE"
        jid=$(sbatch "${opts[@]}" --job-name BuDDI --array "$array" --cpus-per-task "$WORKERS" \
              --mem "${MEM_GB}G" --time "$TIME_LIMIT" --output "$RUN_DIR/logs/BuDDI_%A_task%a.log" \
              "$SELF" "$RUN_DIR" run)
        echo "Submitted batches: job $jid (array $array)  logs: $RUN_DIR/logs/"
        dep=(--dependency "afterok:$jid")
        [[ "$MODE" =~ ^[0-9]+$ ]] && { echo "Single task - run 'bash $SELF $RUN_DIR merge' once it finishes."; exit 0; }
    fi
    mid=$(sbatch "${opts[@]}" "${dep[@]}" --job-name BuDDI_merge --cpus-per-task 1 --mem 4G --time 00:30:00 \
          --output "$RUN_DIR/logs/BuDDI_merge_%j.log" "$SELF" "$RUN_DIR" domerge)
    echo "Submitted merge: job $mid${dep:+ (starts when every batch succeeds)}"
    exit 0
fi

# ------------------------------------------------------------------ inside SLURM
echo "BuDDI job $SLURM_JOB_ID on $(hostname) at $(date)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0 MPLBACKEND=Agg

if [[ "$MODE" == domerge ]]; then
    mapfile -t dirs < <(awk -F'\t' 'NR > 1 { print $6 }' "$CFG/tasks.tsv")
    "$PYTHON" "$BUDDI_PY" --merge "${dirs[@]}" --out "$RUN_DIR/combined"
    echo "Combined tables in $RUN_DIR/combined"
    exit 0
fi

T="${SLURM_ARRAY_TASK_ID:?not an array task}"
IFS=$'\t' read -r _ BATCH UM N FILE_LIST OUT_DIR INPUT_DIR PREG < <(awk -F'\t' -v t="$T" 'NR > 1 && $1 == t' "$CFG/tasks.tsv")
[[ "$PREG" == yes || "$PREG" == no ]] || { echo "tasks.tsv is not in the BuDDI 7.2 format for task $T - re-run Step01" >&2; exit 1; }
echo "Task $T: $BATCH  ($N images at $UM um/px, pregnant: $PREG)  $INPUT_DIR"
if [[ -e "$OUT_DIR/BuDDI_results.xlsx" ]]; then
    mv "$OUT_DIR" "${OUT_DIR}_old_$(date +%Y%m%d_%H%M%S)"   # keep, never overwrite, an earlier result
fi
args=(--file-list "$FILE_LIST" --key "$CFG/key.tsv" --um-per-px "$UM"
      --batch-name "$BATCH" --out "$OUT_DIR" --workers "${SLURM_CPUS_PER_TASK:-$WORKERS}" --pregnant "$PREG")
[[ -n "$GROUP_COL" ]] && args+=(--group-col "$GROUP_COL")
"$PYTHON" -u "$BUDDI_PY" "${args[@]}"
echo "Finished $BATCH at $(date)"
