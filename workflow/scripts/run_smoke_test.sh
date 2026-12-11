#!/bin/bash
# =============================================================================
# run_smoke_test.sh  (reviewer comments C-07 / C-08)
#
# LOCAL / NON-SLURM wrapper for the miniature smoke test: builds the fixture if
# missing, runs the real workflow + containers SYNCHRONOUSLY on this machine with
# config/smoke/config.yaml, and only then checks the expected outputs.
#
#   ON A SLURM CLUSTER, DO NOT USE THIS SCRIPT. Submit the batch entry point,
#   which runs build + workflow + checks on one compute node:
#
#       mkdir -p logs
#       sbatch --account="$SLURM_ACCOUNT" --partition="$SLURM_PARTITION" \
#              workflow/scripts/run_smoke_test.slurm
#
# Why: on a login node `run.sh` self-submits to SLURM and returns immediately,
# so a wrapper that checks outputs after `run.sh` would start checking while the
# job is still queued. This script therefore refuses to run on a SLURM submit
# host (sbatch on PATH, not inside a job) unless FORCE_LOCAL=1 is set, and it
# always runs the workflow with FORCE_LOCAL=1 so run.sh executes in the
# foreground and returns only when the workflow has finished.
#
# Usage (Linux workstation without SLURM, or inside an interactive allocation):
#   bash workflow/scripts/run_smoke_test.sh              # build (if needed) + run + check
#   bash workflow/scripts/run_smoke_test.sh --dry-run    # plan only
# =============================================================================

set -euo pipefail
cd "$(cd "$(dirname "$0")/../.." && pwd)"

SMOKE_CFG="config/smoke/config.yaml"
SMOKE_OUT="results_smoke"
SMOKE_FASTA="resources/smoke/smoke.fa"

if command -v sbatch >/dev/null 2>&1 && [[ -z "${SLURM_JOB_ID:-}" && -z "${FORCE_LOCAL:-}" ]]; then
    cat >&2 <<'MSG'
ERROR: this looks like a SLURM login/submit node (sbatch is on PATH and you are
       not inside a job). On a cluster, submit the smoke test as one batch job:

         bash run.sh --smoke-test          # shortcut; submits the line below
         # or directly:
         mkdir -p logs
         sbatch --account="$SLURM_ACCOUNT" --partition="$SLURM_PARTITION" \
                workflow/scripts/run_smoke_test.slurm

       It prints "SMOKE TEST PASSED" in logs/gatk_smoke_<jobid>.log and exits 0
       on success. (To run here anyway, e.g. on a workstation that merely has
       the SLURM client installed, set FORCE_LOCAL=1.)
MSG
    exit 2
fi

DRY=0
for a in "$@"; do [[ "$a" == "--dry-run" || "$a" == "-n" ]] && DRY=1; done

if [[ "$DRY" == "0" && ( ! -s "$SMOKE_FASTA" || -z "$(ls -A data/smoke 2>/dev/null || true)" ) ]]; then
    echo "Smoke fixture not found - building it first ..."
    bash workflow/scripts/make_smoke_fixture.sh
fi

echo "Running smoke test (config: $SMOKE_CFG) in the foreground ..."
SECONDS=0
if FORCE_LOCAL=1 bash run.sh --configfile "$SMOKE_CFG" "$@"; then rc=0; else rc=$?; fi
echo "run.sh returned $rc after ${SECONDS}s (execution only; excludes first-time container pulls and fixture build)."
[[ "$rc" -eq 0 ]] || { echo "SMOKE TEST FAILED - the workflow did not complete; see logs/." >&2; exit "$rc"; }

# Skip the output check on a dry run.
[[ "$DRY" == "1" ]] && exit 0

echo "Checking smoke-test outputs ..."
bash workflow/scripts/check_smoke_outputs.sh "$SMOKE_OUT" config/smoke/expected_checkpoints.tsv
