#!/bin/bash
#SBATCH --job-name=gatk_pipeline
#SBATCH --output=logs/gatk_pipeline_%j.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=72:00:00

# =============================================================================
# Unified entrypoint for the GATK RNA-seq Snakemake pipeline.
#
#   bash   run.sh                # local; or self-submits via sbatch on HPC
#   bash   run.sh --dry-run      # preview the DAG (works on head nodes)
#   sbatch run.sh                # explicit SLURM submission
#   bash   run.sh --smoke-test   # installation check on the miniature fixture:
#                                #   HPC  -> submits workflow/scripts/run_smoke_test.slurm
#                                #   local-> runs workflow/scripts/run_smoke_test.sh
#
# Execution mode is auto-detected: inside a SLURM job → run; with `sbatch` on
# PATH → submit/plan; otherwise → local. If your local machine has the SLURM
# client installed but you want a plain local run, force it explicitly:
#   export FORCE_LOCAL=1
#
# Requirements on PATH:
#   snakemake               (install however you like: conda/mamba/micromamba/
#                            pip in a venv, or `module load snakemake` on HPC)
#   apptainer or singularity (every scientific tool runs from a container)
#
# ─ HPC settings (everything that varies from one cluster to the next) ────────
# These are ENVIRONMENT VARIABLES, consumed by this script / sbatch. Set them
# once per shell (or in your ~/.bashrc / job script). Local users set nothing.
#
#   REQUIRED on HPC:
#     export SLURM_ACCOUNT=<your_slurm_account>
#     export SLURM_PARTITION=<your_slurm_partition>
#
#   RECOMMENDED on HPC — your cluster's scratch path, where apptainer builds and
#   caches its (multi-GB) container images on fast disk. The path varies by site;
#   check your HPC's docs, or `env | grep -iE 'scratch|tmp'`. Common conventions:
#     export HPC_SCRATCH_DIR=/scratch-shared/$USER   # Snellius / SURF
#     export HPC_SCRATCH_DIR=$SCRATCH                # TACC and sites that set $SCRATCH
#     export HPC_SCRATCH_DIR=/scratch/$USER          # many university clusters
#   If set, it ALWAYS wins. If unset, the script auto-detects scratch from
#   $SCRATCH, /scratch-shared/$USER, /scratch/$USER (first writable, disk-backed
#   path wins) and only falls back to resources/containers/{tmp,cache} in the
#   repo if none exist. An inherited APPTAINER_TMPDIR that is tmpfs (e.g. /tmp on
#   Snellius compute nodes) or anywhere under /tmp is rejected — it would
#   re-trigger the image-build OOM bug. The resolved path is printed at startup.
#
#   OPTIONAL — make extra host dirs visible inside containers (comma-separated);
#   only needed if fastq_dir/output_dir point outside the repo (repo is auto-bound):
#     export EXTRA_BIND_PATHS=/scratch-shared,/tmp
#
#   OPTIONAL — SCRATCH_BIND_PATHS: the scratch MOUNT(S) bound into containers so
#   STAR's heavy BAM-sort temp (written under Snakemake's `tmpdir`, i.e. $TMPDIR
#   on SLURM) is writable from inside the container. Scratch naming is NOT
#   standard across HPCs, so VERIFY the "Binding scratch" line printed at startup
#   names the scratch your cluster actually uses for $TMPDIR; if it does not,
#   set this to your cluster's node-local scratch mount and re-run:
#     export SCRATCH_BIND_PATHS="/your/node-local/scratch"
#   Default probes the common conventions: $SCRATCH (e.g. TACC), SURF/Snellius
#   (/scratch-local, /scratch-shared), and /scratch/$USER (many university
#   clusters); only existing paths are bound. Your HPC_SCRATCH_DIR is always
#   bound too.
#
# The one per-site value that is NOT an env var is `partition_max_runtime` in
# config/config.yaml (your partition's MaxTime, in minutes). It lives in config
# because Snakemake — not this script — consumes it. No other code edits needed.
# =============================================================================

set -euo pipefail

# ── --smoke-test: strip the flag here; it is dispatched after mode detection ─
SMOKE=0
_args=()
for _a in "$@"; do
    if [[ "$_a" == "--smoke-test" ]]; then SMOKE=1; else _args+=("$_a"); fi
done
set -- ${_args[@]+"${_args[@]}"}
unset _a _args

# ── Locate and enter the repository root ────────────────────────────────────
# Note: when SLURM submits a script it copies the file to a spool directory,
# so $0 inside the job no longer points to the repo.  We use SLURM_SUBMIT_DIR
# inside SLURM jobs and fall back to $0 for direct `bash` invocation.
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    if [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/Snakefile" ]]; then
        cd "$SLURM_SUBMIT_DIR"
    else
        echo "ERROR: cannot locate Snakefile from"
        echo "       SLURM_SUBMIT_DIR=${SLURM_SUBMIT_DIR:-<unset>}."
        echo "       Please submit run.sh from the repository root."
        exit 1
    fi
else
    cd "$(cd "$(dirname "$0")" && pwd)"
fi

mkdir -p logs results resources/containers

# ── 1. Verify required tools on PATH ────────────────────────────────────────
# We do NOT require `conda` itself. The user may have activated their
# snakemake env with mamba/micromamba (or used pip in a venv, or
# `module load snakemake` on HPC) — `conda` may not exist in that shell.
# The only thing that matters is that `snakemake` is callable here.
if ! command -v snakemake >/dev/null 2>&1; then
    echo "ERROR: 'snakemake' not found on PATH."
    echo "Activate a snakemake environment first, for example:"
    echo "  conda activate snakemake_env       # if you used conda"
    echo "  mamba activate snakemake_env       # if you used mamba"
    echo "  micromamba activate snakemake_env  # if you used micromamba"
    echo "  module load snakemake              # on HPC with environment modules"
    echo "  source <your-venv>/bin/activate    # if you pip-installed snakemake"
    exit 1
fi
echo "Snakemake : $(snakemake --version)"

# ── Housekeeping fast-paths (no sbatch, no apptainer needed) ────────────────
# Operations like --unlock and --cleanup-metadata only touch .snakemake/
# bookkeeping files. Routing them through sbatch would waste a job slot
# (and queue wait) on a sub-second operation, so we short-circuit here.
# Typical use: a previous run was killed un-gracefully (SLURM timeout, OOM,
# scancel, node failure) and left a stale lock. Running `bash run.sh --unlock`
# on a head node clears it in seconds; the next `bash run.sh` then resumes
# from the first missing output.
for arg in "$@"; do
    case "$arg" in
        --unlock|--cleanup-metadata|--report|--report=*)
            # --report builds report.html (DAG + runtimes + provenance) from the
            # .snakemake metadata of a completed run; like --unlock it only reads
            # bookkeeping, so it runs locally with no sbatch/apptainer needed.
            # Example: bash run.sh --report report.html
            echo "Housekeeping: running snakemake $arg locally (no sbatch)."
            exec snakemake --snakefile Snakefile "$@"
            ;;
    esac
done

if command -v apptainer >/dev/null 2>&1; then
    echo "Apptainer : $(apptainer --version | head -1)"
elif command -v singularity >/dev/null 2>&1; then
    echo "Singularity : $(singularity --version | head -1)"
else
    echo "ERROR: neither apptainer nor singularity found on PATH."
    echo "       Every scientific tool in this pipeline runs from a container,"
    echo "       so one of them is required. Install apptainer (preferred) or"
    echo "       singularity, or 'module load apptainer' on HPC."
    exit 1
fi

# ── Apptainer scratch space (must be disk-backed) ───────────────────────────
# On some HPCs (e.g. Snellius) /tmp is tmpfs (RAM-backed), so apptainer's
# default build location eats the job's memory budget and large images
# (GATK, STAR) OOM-kill the driver during `mksquashfs`.
#
# Resolution order (first match wins). Explicit user choice beats inherited
# environment, which is the most-suspect input:
#   1. HPC_SCRATCH_DIR set by the user → ${HPC_SCRATCH_DIR}/apptainer-{tmp,cache}.
#      This is the explicit override and ALWAYS wins, even over an inherited
#      APPTAINER_TMPDIR.
#   2. A *safe* inherited APPTAINER_TMPDIR — used as-is, UNLESS it is tmpfs
#      (e.g. /tmp on Snellius compute nodes) or anywhere under /tmp, in which case
#      we discard it with a warning. /tmp is small, shared, often auto-purged, and
#      is tmpfs on compute nodes, so it would re-trigger the OOM bug during
#      mksquashfs.
#   3. Auto-detect from common HPC conventions: $SCRATCH, /scratch-shared/$USER,
#      /scratch/$USER. First path that is writable AND not tmpfs wins.
#   4. In-repo fallback: $(pwd)/resources/containers/{tmp,cache}.

# Returns 0 if $1 is a directory on a tmpfs filesystem.
is_tmpfs() {
    [[ -d "$1" ]] || return 1
    local t
    t=$(stat -f -c %T "$1" 2>/dev/null || echo "")
    [[ "$t" == "tmpfs" ]]
}

# Returns 0 if $1 is /tmp or a path under it. /tmp is never a safe place to build
# multi-GB images: small, shared, often auto-purged, and tmpfs on many compute nodes.
is_under_tmp() {
    case "$1" in
        /tmp|/tmp/*) return 0 ;;
        *)           return 1 ;;
    esac
}

# Step 1: an explicit HPC_SCRATCH_DIR is the user's override and always wins.
# Drop any inherited APPTAINER_TMPDIR so Step 4 derives it from scratch instead.
if [[ -n "${HPC_SCRATCH_DIR:-}" && -n "${APPTAINER_TMPDIR:-}" ]]; then
    echo "Note: HPC_SCRATCH_DIR is set; ignoring inherited APPTAINER_TMPDIR=$APPTAINER_TMPDIR."
    unset APPTAINER_TMPDIR APPTAINER_CACHEDIR
fi

# Step 2: reject an inherited APPTAINER_TMPDIR that is unsafe for image builds —
# tmpfs (RAM-backed, OOMs the driver) or anything under /tmp (small/shared/purged,
# and tmpfs on compute nodes). Either way, fall through to auto-detect below.
if [[ -n "${APPTAINER_TMPDIR:-}" ]] && { is_tmpfs "$APPTAINER_TMPDIR" || is_under_tmp "$APPTAINER_TMPDIR"; }; then
    echo "WARNING: ignoring APPTAINER_TMPDIR=$APPTAINER_TMPDIR"
    echo "         (tmpfs or under /tmp — unsafe for multi-GB image builds; would"
    echo "         risk OOM or a full /tmp). Falling back to scratch auto-detect."
    unset APPTAINER_TMPDIR APPTAINER_CACHEDIR
fi

# Step 3: if HPC_SCRATCH_DIR and APPTAINER_TMPDIR are both unset, probe for
# scratch using common HPC conventions.
if [[ -z "${APPTAINER_TMPDIR:-}" && -z "${HPC_SCRATCH_DIR:-}" ]]; then
    for _cand in "${SCRATCH:-}" "/scratch-shared/${USER:-}" "/scratch/${USER:-}"; do
        [[ -z "$_cand" || "$_cand" == "/scratch-shared/" || "$_cand" == "/scratch/" ]] && continue
        if mkdir -p "$_cand" 2>/dev/null && [[ -w "$_cand" ]] && ! is_tmpfs "$_cand"; then
            HPC_SCRATCH_DIR="$_cand"
            echo "Auto-detected scratch: $HPC_SCRATCH_DIR"
            echo "         (Override with: export HPC_SCRATCH_DIR=<path>)"
            break
        fi
    done
    unset _cand
fi

# Step 4: derive final APPTAINER_TMPDIR / APPTAINER_CACHEDIR.
if [[ -n "${HPC_SCRATCH_DIR:-}" ]]; then
    : "${APPTAINER_TMPDIR:=${HPC_SCRATCH_DIR}/apptainer-tmp}"
    : "${APPTAINER_CACHEDIR:=${HPC_SCRATCH_DIR}/apptainer-cache}"
else
    : "${APPTAINER_TMPDIR:=$(pwd)/resources/containers/tmp}"
    : "${APPTAINER_CACHEDIR:=$(pwd)/resources/containers/cache}"
fi
mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"
export HPC_SCRATCH_DIR APPTAINER_TMPDIR APPTAINER_CACHEDIR
export SINGULARITY_TMPDIR="$APPTAINER_TMPDIR" SINGULARITY_CACHEDIR="$APPTAINER_CACHEDIR"
echo "Apptainer scratch : $APPTAINER_TMPDIR"

# ── 2. Build the singularity --bind argument ────────────────────────────────
# Every host path a container must read/write has to be bound in. We always bind
# the repo ($(pwd)) and any user-supplied EXTRA_BIND_PATHS.
SING_BIND="$(pwd)"
if [[ -n "${EXTRA_BIND_PATHS:-}" ]]; then
    SING_BIND="${SING_BIND},${EXTRA_BIND_PATHS}"
fi

# Bind scratch so tools that write large intermediate files (notably STAR's
# _STARtmp/ during BAM sort, ~20-40 GB) can use Snakemake's `tmpdir` resource,
# which on SLURM resolves to the node-local scratch the scheduler exposes via
# $TMPDIR (e.g. Snellius: /scratch-local/<user>.<jobid>). The CONTAINER can only
# write there if the scratch MOUNT is bound. Scratch naming is not standardized,
# so the list is overridable (SCRATCH_BIND_PATHS, space- or comma-separated) and
# HPC_SCRATCH_DIR is included; we bind only paths that exist, de-duplicated.
# The default probes the same common conventions as the apptainer-scratch
# resolver above — SURF/Snellius (/scratch-local, /scratch-shared), sites that
# export $SCRATCH (e.g. TACC), and the /scratch/$USER layout of many university
# clusters — so STAR's heavy temp reaches node-local scratch without the user
# having to set anything on those systems. Non-existent entries are skipped.
SCRATCH_BIND_PATHS="${SCRATCH_BIND_PATHS:-${SCRATCH:-} /scratch-local /scratch-shared /scratch/${USER:-}}"
_bound_scratch=""
for _scratch in ${SCRATCH_BIND_PATHS//,/ } "${HPC_SCRATCH_DIR:-}"; do
    # Skip empties and the bare "/scratch/" left when $USER is unset.
    [[ -z "$_scratch" || "$_scratch" == "/scratch/" || ! -d "$_scratch" ]] && continue
    case ",${SING_BIND}," in *",${_scratch},"*) continue ;; esac   # skip duplicates
    SING_BIND="${SING_BIND},${_scratch}"
    _bound_scratch="${_bound_scratch:+${_bound_scratch} }${_scratch}"
done
unset _scratch
if [[ -n "$_bound_scratch" ]]; then
    echo "Binding scratch   : ${_bound_scratch}"
    echo "         VERIFY this includes the scratch your cluster uses for \$TMPDIR."
    echo "         If not: export SCRATCH_BIND_PATHS=\"/your/node-local/scratch\" and re-run."
else
    echo "WARNING: no scratch mount found to bind (looked for: ${SCRATCH_BIND_PATHS}"
    echo "         and HPC_SCRATCH_DIR). STAR's heavy BAM-sort temp could fall back to"
    echo "         the project filesystem and hit a quota/size cap (truncated sort)."
    echo "         Set SCRATCH_BIND_PATHS to your cluster's node-local scratch mount:"
    echo "           export SCRATCH_BIND_PATHS=\"/your/node-local/scratch\""
fi

# ── 3. Decide execution mode ────────────────────────────────────────────────
DRY=0
for arg in "$@"; do
    [[ "$arg" == "--dry-run" || "$arg" == "-n" ]] && DRY=1
done

if [[ -n "${FORCE_LOCAL:-}" ]]; then
    # Explicit override: run here, ignore SLURM even if sbatch is on PATH.
    # Needed on workstations that have the SLURM client installed but where you
    # want a plain local run (otherwise the sbatch-on-PATH check below would
    # misclassify the machine as an HPC submit node).
    MODE="local"
elif [[ -n "${SLURM_JOB_ID:-}" ]]; then
    MODE="slurm-job"
elif command -v sbatch >/dev/null 2>&1; then
    # On a head node with sbatch available.
    # Real runs self-submit via sbatch; --dry-run plans locally.
    if [[ "$DRY" == "1" ]]; then
        MODE="slurm-plan"
    else
        MODE="slurm-submit"
    fi
else
    MODE="local"
fi

# ── 3b. Smoke test shortcut (bash run.sh --smoke-test) ──────────────────────
# A thin dispatcher to the two documented smoke-test entry points, so users need
# one command on every platform. The acceptance checks always run only after
# the workflow has finished:
#   * HPC login node -> submits run_smoke_test.slurm, which builds the fixture,
#     runs the workflow and then the checks inside ONE batch job;
#   * inside a SLURM allocation -> runs run_smoke_test.slurm in place;
#   * local machine -> runs run_smoke_test.sh in the foreground.
if [[ "$SMOKE" == "1" ]]; then
    case "$MODE" in
    slurm-submit|slurm-plan)
        if [[ "$DRY" == "1" ]]; then
            echo "Smoke test dry run (plans locally, submits nothing):"
            exec env FORCE_LOCAL=1 bash workflow/scripts/run_smoke_test.sh "$@"
        fi
        if [[ -z "${SLURM_ACCOUNT:-}" || -z "${SLURM_PARTITION:-}" ]]; then
            echo "ERROR: please export SLURM_ACCOUNT and SLURM_PARTITION first (see Step 3)."
            exit 1
        fi
        mkdir -p logs
        jid=$(sbatch --parsable \
                --chdir="$(pwd)" \
                --account="$SLURM_ACCOUNT" \
                --partition="$SLURM_PARTITION" \
                --export=ALL \
                workflow/scripts/run_smoke_test.slurm)
        jid="${jid%%;*}"
        echo "Submitted smoke test as SLURM job $jid (workflow/scripts/run_smoke_test.slurm)."
        echo "It has passed when the job ends COMPLETED with exit code 0:0 and the log"
        echo "ends with \"SMOKE TEST PASSED\":"
        echo "  sacct -j $jid --format=JobID,State,ExitCode,Elapsed,MaxRSS"
        echo "  tail -n 40 logs/gatk_smoke_${jid}.log"
        exit 0
        ;;
    slurm-job)
        exec bash workflow/scripts/run_smoke_test.slurm
        ;;
    local)
        exec env FORCE_LOCAL=1 bash workflow/scripts/run_smoke_test.sh "$@"
        ;;
    esac
fi

# ── 4. Run ──────────────────────────────────────────────────────────────────
case "$MODE" in
slurm-submit)
    if [[ -z "${SLURM_ACCOUNT:-}" || -z "${SLURM_PARTITION:-}" ]]; then
        echo "ERROR: please export SLURM_ACCOUNT and SLURM_PARTITION before running:"
        echo "  export SLURM_ACCOUNT=<your_account>"
        echo "  export SLURM_PARTITION=<your_partition>"
        echo "Or, to run on THIS machine without SLURM (e.g. a workstation that"
        echo "happens to have the sbatch client installed):"
        echo "  export FORCE_LOCAL=1"
        exit 1
    fi
    if [[ -z "${HPC_SCRATCH_DIR:-}" ]]; then
        echo "WARNING: HPC_SCRATCH_DIR is not set; apptainer will build images"
        echo "         under $(pwd)/resources/containers. This works, but on HPC"
        echo "         the recommended setup is to point it at fast scratch, e.g."
        echo "           export HPC_SCRATCH_DIR=/scratch-shared/\$USER"
        echo "         See the header of run.sh for site-specific examples."
    fi
    echo "Self-submitting via sbatch (account=$SLURM_ACCOUNT, partition=$SLURM_PARTITION)"
    exec sbatch \
        --chdir="$(pwd)" \
        --account="$SLURM_ACCOUNT" \
        --partition="$SLURM_PARTITION" \
        --export=ALL,SLURM_ACCOUNT,SLURM_PARTITION,EXTRA_BIND_PATHS,SCRATCH_BIND_PATHS,HPC_SCRATCH_DIR,APPTAINER_TMPDIR,APPTAINER_CACHEDIR \
        "$0" "$@"
    ;;
slurm-job|slurm-plan)
    if [[ -z "${SLURM_ACCOUNT:-}" || -z "${SLURM_PARTITION:-}" ]]; then
        echo "ERROR: SLURM_ACCOUNT and SLURM_PARTITION must be set in the environment."
        echo "       (Or set FORCE_LOCAL=1 to run on this machine without SLURM.)"
        exit 1
    fi
    snakemake \
        --snakefile Snakefile \
        --profile workflow/profiles/slurm \
        --singularity-args "--bind ${SING_BIND}" \
        --default-resources \
            "slurm_account=${SLURM_ACCOUNT}" \
            "slurm_partition=${SLURM_PARTITION}" \
            "runtime=600" "mem_mb=8000" \
        "$@"
    ;;
local)
    snakemake \
        --snakefile Snakefile \
        --profile workflow/profiles/local \
        --singularity-args "--bind ${SING_BIND}" \
        "$@"
    ;;
esac
