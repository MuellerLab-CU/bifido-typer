#!/bin/bash
#SBATCH --job-name=bifido-typer
#SBATCH --partition=acpu             # sinfo -s  to confirm
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=24:00:00
# Relative to --chdir, the project folder. A file, not logs/%j: Slurm does not
# create folders, and a missing one loses this log without a word.
#SBATCH --output=snakemake-%j.log
# To be emailed, add on the command line: --mail-type=END,FAIL --mail-user=YOU
# (a placeholder address here would make sbatch refuse the job).

# Development helper, not part of the package: runs the workflow on one project
# from a Slurm job, so that closing a terminal or losing a login node does not
# stop it. `bifido-typer run` replaces it.
#
# This job is the ORCHESTRATOR: it submits each rule's work as its own Slurm job
# (profiles/slurm) and waits. It needs little itself, but a long --time: it must
# outlive every job it submits.
#
#   # check the plan first, on a login node, in seconds; nothing is submitted
#   cd /scratch/alpine/$USER/bt-test
#   bash /projects/$USER/bifido-typer/dev/run_snakemake.sbatch --dry-run
#
#   # then the real run
#   sbatch --chdir=/scratch/alpine/$USER/bt-test \
#       /projects/$USER/bifido-typer/dev/run_snakemake.sbatch -- --config keep_bams=true
#
# Anything after -- (and anything not recognised) goes to snakemake unchanged:
# --until map, --forcerun map, --rerun-triggers mtime, ...
#
# TWO ENVIRONMENTS, on purpose: this job runs in the outer one (snakemake, the
# Slurm plugin and bifido-typer: --env, default "bifido-typer-dev"); each tool rule
# runs in the one Snakemake builds from workflow/envs/ (the profile's
# software-deployment-method: conda).

set -euo pipefail

usage() {
cat <<'EOF'
Usage: run_snakemake.sbatch [options] [-- extra snakemake args]

Run from the project folder (sbatch --chdir=PROJECT, or cd PROJECT first).

  --snakefile FILE   (default: workflow/Snakefile of the clone this script is in)
  --profile DIR      (default: profiles/slurm in the project)
  --env NAME         conda env with snakemake and bifido-typer
                                                   (default: bifido-typer-dev)
  --dry-run, -n      print the plan and exit; submits nothing
  --unlock           release the lock a killed run left, then exit
  -h, --help

Everything else is passed to snakemake unchanged.
EOF
}

# Under sbatch, Slurm runs a copy of this script from its own spool folder, so
# the script's own path does not lead back to the clone. Slurm records the path
# it was submitted from; ask for that.
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    SCRIPT=$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null \
        | sed -n 's/^ *Command=\([^ ]*\).*/\1/p')
else
    SCRIPT="${BASH_SOURCE[0]}"
fi
SNAKEFILE=""
if [[ -n "$SCRIPT" && -f "$SCRIPT" ]]; then
    SNAKEFILE="$(cd "$(dirname "$SCRIPT")/.." && pwd)/workflow/Snakefile"
fi

PROJECT="$PWD"; PROFILE="profiles/slurm"; ENV="${BIFIDO_TYPER_ENV:-bifido-typer-dev}"
DRY=0; UNLOCK=0; EXTRA=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --snakefile)  SNAKEFILE="$2"; shift 2 ;;
    --profile)    PROFILE="$2"; shift 2 ;;
    --env)        ENV="$2"; shift 2 ;;
    --dry-run|-n) DRY=1; shift ;;
    --unlock)     UNLOCK=1; shift ;;
    -h|--help)    usage; exit 0 ;;
    --)           shift; EXTRA+=("$@"); break ;;
    *)            EXTRA+=("$1"); shift ;;
  esac
done

# ---- preflight -----------------------------------------------------------
# Each of these fails confusingly an hour later, so check now.
[[ -f config/config.yaml ]] || {
    echo "ERROR: no config/config.yaml in $PROJECT." >&2
    echo "       Run from the project folder: sbatch --chdir=PROJECT ..." >&2
    exit 1; }
[[ -n "$SNAKEFILE" && -f "$SNAKEFILE" ]] || {
    echo "ERROR: Snakefile not found ('${SNAKEFILE:-unknown}'); pass --snakefile." >&2
    exit 1; }
[[ -f "$PROFILE/config.yaml" ]] || {
    echo "ERROR: no profile at $PROFILE/config.yaml" >&2; exit 1; }

if ! command -v conda >/dev/null 2>&1; then
    module load miniforge 2>/dev/null || module load anaconda 2>/dev/null || true
fi
# shellcheck source=/dev/null
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV" 2>/dev/null || {
    echo "ERROR: could not activate conda env '$ENV'; pass --env NAME." >&2
    exit 1; }

python3 -c "import bifido_typer, snakemake_executor_plugin_slurm" 2>/dev/null || {
    echo "ERROR: env '$ENV' lacks bifido-typer or the Slurm plugin." >&2
    echo "       Create it from the clone's environment.yml, then pip install -e ." >&2
    exit 1; }

SM_VER=$(snakemake --version 2>/dev/null | sed -n 1p)
SM_MAJOR=${SM_VER%%.*}
if ! [[ "$SM_MAJOR" =~ ^[0-9]+$ ]] || (( SM_MAJOR < 8 )); then
    echo "ERROR: snakemake '$SM_VER'; this workflow needs 8 or newer." >&2
    exit 1
fi

echo "job        : ${SLURM_JOB_ID:-interactive} on $(hostname)"
echo "started    : $(date)"
echo "project    : $PROJECT"
echo "snakefile  : $SNAKEFILE"
echo "profile    : $PROFILE"
echo "snakemake  : $SM_VER  (env: ${CONDA_DEFAULT_ENV:-?})"
echo "bifido-typer: $(bifido-typer --version | sed -n 1p)"
echo "extra args : ${EXTRA[*]:-<none>}"
echo

SM=(snakemake -s "$SNAKEFILE" -d "$PROJECT" --profile "$PROFILE")

# ---- unlock --------------------------------------------------------------
# A killed orchestrator leaves .snakemake/locks behind and the next run refuses
# to start. Behind a flag: unlocking a run that is still going corrupts it.
if [[ "$UNLOCK" == "1" ]]; then
    "${SM[@]}" --unlock
    echo "Unlocked. Submit again without --unlock."
    exit 0
fi

# ---- dry run -------------------------------------------------------------
# With the same profile as the real run, so the plan shows its threads and
# resources. Nothing is submitted and no environment is built.
if [[ "$DRY" == "1" ]]; then
    echo "--- dry run (nothing will be submitted) ---"
    "${SM[@]}" -n -p "${EXTRA[@]+"${EXTRA[@]}"}"
    exit 0
fi

# ---- the real run --------------------------------------------------------
echo "--- running ---"
t0=$SECONDS
set +e
"${SM[@]}" "${EXTRA[@]+"${EXTRA[@]}"}"
RC=$?
set -e
DT=$((SECONDS - t0))

echo
echo "=============================================================="
echo "snakemake exited $RC after $((DT / 3600))h$(( (DT % 3600) / 60 ))m"
echo "finished   : $(date)"
echo "=============================================================="

if (( RC != 0 )); then
    cat >&2 <<EOF

The workflow did not complete. Next steps:

  * each job's own log is under results/logs/<rule>/
  * .snakemake/log/ holds Snakemake's record of which job failed
  * submitting again resumes: finished jobs are skipped
  * if this job was killed rather than failed, release the lock first:
        bash $SCRIPT --unlock
EOF
fi

if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    echo
    echo "This job was only the orchestrator; the work ran as separate jobs."
    echo "    sacct -S \$(date -d '1 day ago' +%F) -u \$USER --units=M \\"
    echo "          --format=JobID%20,JobName%18,Elapsed,TotalCPU,MaxRSS,State | grep -v '\\.'"
fi

exit $RC
