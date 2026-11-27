#!/bin/bash
# The benchmark's steps as SLURM jobs, or here one after another where there is no SLURM:
#
#   bash benchmarks/run.sh status          # what each step has left to do (the scripts' --check), nothing submitted
#   bash benchmarks/run.sh download        # GTDB, Eukore, the tools' environment: one job on [slurm] download
#   bash benchmarks/run.sh simulate [N]    # the datasets: N array tasks ([slurm] simulate_tasks), compute nodes
#   bash benchmarks/run.sh lotus [N]       # lotus3 on every dataset: N array tasks ([slurm] run_tasks)
#   bash benchmarks/run.sh evaluate        # the scores and tables, one job
#   bash benchmarks/run.sh bench [N]       # simulate -> lotus (N tasks) -> evaluate, each after the one before
#   bash benchmarks/run.sh all [N]         # download, then bench after it
#
# AFTER=<job> makes the first job wait for that job (e.g. a download submitted before). DRY=1 prints the sbatch calls
# and submits nothing. Every path, and the jobs' partitions, cores and memory, come from bench.conf
# ($LOTUS_BENCH_CONF, else benchmarks/bench.conf): its [slurm] section. Each script redoes only what its stamps say is
# due, so a step submitted again goes on where it stopped. A failed lotus3 run never holds back evaluate, which
# scores what is there. Without SLURM ([slurm] use = no, or no sbatch on the PATH) the steps run here, one after
# another, under [slurm] lock where it is set (one long job at a time on a shared machine).
set -Eeuo pipefail
trap 'rc=$?; echo "line $LINENO: \"$BASH_COMMAND\" exited $rc" >&2' ERR

STEP=${1:?give status, download, simulate, lotus, evaluate, bench or all}
# sbatch runs a copy of this script from its spool folder: a job gets the script's own path from the submitting call
if [[ -n ${SLURM_JOB_ID:-} && -n ${BENCH_RUN_SH:-} ]]; then SELF=$BENCH_RUN_SH; else SELF=$(readlink -f "$0"); fi
BENCH_DIR=$(dirname "$SELF")
REPO=$(dirname "$BENCH_DIR")
LOTUS_BENCH_CONF=${LOTUS_BENCH_CONF:-$BENCH_DIR/bench.conf}
if [[ ! -f $LOTUS_BENCH_CONF ]]; then
    echo "no configuration at $LOTUS_BENCH_CONF: copy benchmarks/bench.conf.example there, or name it with" \
        "LOTUS_BENCH_CONF" >&2
    exit 1
fi
LOTUS_BENCH_CONF=$(CDPATH= cd -- "$(dirname "$LOTUS_BENCH_CONF")" && pwd)/$(basename "$LOTUS_BENCH_CONF")
export LOTUS_BENCH_CONF
PY=${PYTHON:-python3}

conf() {  # conf SECTION KEY [DEFAULT]: a value of bench.conf (paths made whole)
    "$PY" "$BENCH_DIR/common.py" get "$@"
}

USE=$(conf slurm use)
if [[ -z $USE ]]; then
    if command -v sbatch > /dev/null; then USE=yes; else USE=no; fi
fi
LOGS=$(conf slurm logs)
LOCK=$(conf slurm lock)
ENV_NAME=$(conf slurm env)
SIM_TASKS=$(conf slurm simulate_tasks 1)
RUN_TASKS=$(conf slurm run_tasks 1)
LOCAL_SCRATCH=$(conf slurm local_scratch)
read -r -a SBATCH_ALL <<< "$(conf slurm all)"
read -r -a SBATCH_DOWNLOAD <<< "$(conf slurm download)"
read -r -a SBATCH_COMPUTE <<< "$(conf slurm compute)"
read -r -a SBATCH_RUN <<< "$(conf slurm run)"
read -r -a SBATCH_EVALUATE <<< "$(conf slurm evaluate)"
(( ${#SBATCH_RUN[@]} )) || SBATCH_RUN=(${SBATCH_COMPUTE[@]+"${SBATCH_COMPUTE[@]}"})
(( ${#SBATCH_EVALUATE[@]} )) || SBATCH_EVALUATE=(${SBATCH_COMPUTE[@]+"${SBATCH_COMPUTE[@]}"})
# the job IDs this call submitted, for the scancel line (a file: steps run inside $(...) subshells)
JOBS_FILE=$(mktemp)
trap 'rm -f "$JOBS_FILE"' EXIT

say() { echo "$(date +%H:%M:%S) $*"; }

submit() {  # submit NAME [sbatch's options] -- STEP [ARGS]: prints the job's ID
    local name=$1 opts=() id=%j call jid
    shift
    while [[ $1 != -- ]]; do opts+=("$1"); shift; done
    shift
    [[ " ${opts[*]-} " != *" --array="* ]] || id=%A_%a
    [[ -z $LOGS ]] || opts+=(-o "$LOGS/$name.$id.otxt" -e "$LOGS/$name.$id.etxt")
    call=(sbatch --parsable -J "lotus3-bench-$name" ${SBATCH_ALL[@]+"${SBATCH_ALL[@]}"} ${opts[@]+"${opts[@]}"}
        "$SELF" "$@")
    if [[ -n ${DRY:-} ]]; then
        printf '%q ' "${call[@]}" >&2
        echo >&2
        echo "DRY_$name"
        return 0
    fi
    if ! jid=$(env BENCH_RUN_SH="$SELF" LOTUS_BENCH_CONF="$LOTUS_BENCH_CONF" "${call[@]}") || [[ -z $jid ]]; then
        { echo "sbatch refused $name, submitted as:"; printf ' %q' "${call[@]}"; echo; } >&2
        exit 1
    fi
    echo "${jid%%;*}"
}

run_here() {  # run_here STEP [ARGS]: an inner step in this shell, under [slurm] lock where it is set
    if [[ -n ${DRY:-} ]]; then
        echo "here: bash $SELF $*" >&2
        return 0
    fi
    if [[ -n $LOCK ]]; then
        say "waiting for $LOCK (one long job at a time)"
        flock "$LOCK" bash "$SELF" "$@"
    else
        bash "$SELF" "$@"
    fi
}

dependency() {  # dependency KIND ID...: sbatch's --dependency option for the IDs that are jobs
    local kind=$1 ids=() id
    shift
    for id in "$@"; do [[ -z $id || $id == here ]] || ids+=("$id"); done
    (( ${#ids[@]} )) || return 0
    local IFS=:
    echo "--dependency=$kind:${ids[*]} --kill-on-invalid-dep=yes"
}

step() {  # step NAME AFTER KIND [sbatch's options] -- INNER [ARGS]: a job after AFTER (KIND: afterok, afterany, or
    # a whole --dependency option), or the step run here; prints the job's ID or "here"
    local name=$1 after=$2 kind=$3 rc=0 dep
    shift 3
    if [[ $USE == yes ]]; then
        local id opts=()
        if [[ $kind == --dependency=* ]]; then dep=$kind; else dep=$(dependency "$kind" "$after"); fi
        while [[ $1 != -- ]]; do opts+=("$1"); shift; done
        # shellcheck disable=SC2086
        id=$(submit "$name" ${opts[@]+"${opts[@]}"} $dep "$@")
        echo "$id" >> "$JOBS_FILE"
        say "$name: job $id${after:+ (after $after)}" >&2
        echo "$id"
    else
        while [[ $1 != -- ]]; do shift; done
        shift
        run_here "$@" >&2 || rc=$?
        (( rc == 0 )) || say "$name failed here (status $rc)" >&2
        echo here
    fi
}

array_step() {  # array_step NAME AFTER TASKS [sbatch's options] -- INNER: TASKS array jobs (each --chunk I/TASKS),
    # then one job after them however they ended (what a task left); prints the last job's ID
    local name=$1 after=$2 tasks=$3 array
    shift 3
    if [[ $USE == yes ]] && (( tasks > 1 )); then
        local opts=()
        while [[ $1 != -- ]]; do opts+=("$1"); shift; done
        shift
        array=$(step "$name" "$after" afterok ${opts[@]+"${opts[@]}"} --array=1-"$tasks" -- "$1" "$tasks")
        # after the array however it ended, but only once AFTER succeeded: where AFTER fails SLURM cancels the
        # array, which satisfies afterany, and the last job would do all the work alone
        local dep="--dependency=afterany:$array --kill-on-invalid-dep=yes"
        [[ -z $after || $after == here ]] || dep="--dependency=afterok:$after,afterany:$array --kill-on-invalid-dep=yes"
        [[ -z ${DRY:-} ]] || dep="--dependency=afterany:$array"
        step "${name}_last" "$array" "$dep" ${opts[@]+"${opts[@]}"} -- "$1"
    else
        step "$name" "$after" afterok "$@"
    fi
}

activate() {  # [slurm] env inside a job: the micromamba environment the scripts run in (none where it is empty)
    [[ -n $ENV_NAME ]] || return 0
    set +eu
    eval "$(micromamba shell hook -s bash)"
    [[ ${CONDA_DEFAULT_ENV:-} == "$ENV_NAME" ]] || micromamba activate "$ENV_NAME"
    set -eu
}

in_job() {  # what every inner step does first: where it runs, its environment, its scratch on the node's disk
    echo "SLURM job ${SLURM_JOB_ID:--} (array ${SLURM_ARRAY_JOB_ID:--} task ${SLURM_ARRAY_TASK_ID:--}) on" \
        "$HOSTNAME: $STEP, ${SLURM_CPUS_PER_TASK:-?} cores; $LOTUS_BENCH_CONF"
    activate
    if [[ $LOCAL_SCRATCH == yes && -n ${SLURM_LOCAL_SCRATCH:-} && $STEP != _download ]]; then
        if mkdir -p "$SLURM_LOCAL_SCRATCH/lotus3_bench" 2> /dev/null; then
            export LOTUS_BENCH_SCRATCH=$SLURM_LOCAL_SCRATCH/lotus3_bench
        else
            echo "no local scratch at $SLURM_LOCAL_SCRATCH (give the job --localscratch): [paths] scratch_dir instead"
        fi
    fi
    cd "$REPO"
}

chunk() {  # chunk N: --chunk I/N inside an array task, nothing otherwise
    [[ -z ${1:-} || -z ${SLURM_ARRAY_TASK_ID:-} ]] || echo "--chunk $SLURM_ARRAY_TASK_ID/$1"
}

bench() {  # bench AFTER SIM_TASKS RUN_TASKS: simulate -> lotus -> evaluate
    local sim run
    sim=$(array_step simulate "$1" "$2" ${SBATCH_COMPUTE[@]+"${SBATCH_COMPUTE[@]}"} -- _simulate)
    run=$(array_step lotus "$sim" "$3" ${SBATCH_RUN[@]+"${SBATCH_RUN[@]}"} -- _lotus)
    step evaluate "$run" afterany ${SBATCH_EVALUATE[@]+"${SBATCH_EVALUATE[@]}"} -- _evaluate > /dev/null
}

[[ -z $LOGS || -n ${DRY:-} || $STEP == _* ]] || mkdir -p "$LOGS"
case $STEP in
status)
    for script in download.py simulate.py run_lotus.py evaluate.py; do
        rc=0
        out=$("$PY" "$BENCH_DIR/$script" --check 2>&1) || rc=$?
        case $rc in
        0) echo "$script: nothing due" ;;
        3) echo "$script: due"; grep -E ' due ' <<< "$out" | head -20 | sed 's/^/    /' || true ;;
        *) echo "$script: --check failed (status $rc)"; tail -3 <<< "$out" | sed 's/^/    /' ;;
        esac
    done
    echo "jobs: [slurm] use = $USE${LOGS:+, logs in $LOGS}"
    ;;
download)
    step download "${AFTER:-}" afterok ${SBATCH_DOWNLOAD[@]+"${SBATCH_DOWNLOAD[@]}"} -- _download > /dev/null
    ;;
simulate)
    array_step simulate "${AFTER:-}" "${2:-$SIM_TASKS}" ${SBATCH_COMPUTE[@]+"${SBATCH_COMPUTE[@]}"} -- _simulate \
        > /dev/null
    ;;
lotus)
    array_step lotus "${AFTER:-}" "${2:-$RUN_TASKS}" ${SBATCH_RUN[@]+"${SBATCH_RUN[@]}"} -- _lotus > /dev/null
    ;;
evaluate)
    step evaluate "${AFTER:-}" afterany ${SBATCH_EVALUATE[@]+"${SBATCH_EVALUATE[@]}"} -- _evaluate > /dev/null
    ;;
bench)
    bench "${AFTER:-}" "$SIM_TASKS" "${2:-$RUN_TASKS}"
    ;;
all)
    dl=$(step download "${AFTER:-}" afterok ${SBATCH_DOWNLOAD[@]+"${SBATCH_DOWNLOAD[@]}"} -- _download)
    bench "$dl" "$SIM_TASKS" "${2:-$RUN_TASKS}"
    ;;
# ---------------------------------------------------------------------------------------- the steps inside a job
_download)
    in_job
    "$PY" benchmarks/download.py
    ;;
_simulate)
    in_job
    # shellcheck disable=SC2046
    "$PY" benchmarks/simulate.py $(chunk "${2:-}")
    ;;
_lotus)
    in_job
    # shellcheck disable=SC2046
    "$PY" benchmarks/run_lotus.py $(chunk "${2:-}")
    ;;
_evaluate)
    in_job
    "$PY" benchmarks/evaluate.py
    ;;
*)
    echo "unknown step: $STEP (status, download, simulate, lotus, evaluate, bench, all)" >&2
    exit 1
    ;;
esac
if [[ $USE == yes && $STEP != _* && -s $JOBS_FILE ]]; then
    say "submitted; to stop: scancel $(tac "$JOBS_FILE" | tr '\n' ' ')"
fi
