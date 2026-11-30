#!/bin/bash
#SBATCH --job-name=edit_score
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --time=72:00:00
#SBATCH --output=edit_score_%j.log
# The edit/score test suite on one reserved node (config_hpc.yaml): data, indexes, referee, runs, report.
#   EDIT_WORK   genomes, indexes, reads, truth, runs; default /tmp/$USER/edit_score. Several nodes
#               may share one on a shared filesystem when their selections (SETS, KIND, TOOL,
#               THREADS) do not overlap; run the data steps (STEPS="fetch build reads index truth")
#               once first.
#   EDIT_TOOLS  the PREFIX of benchmark/paper/build_tools.sh (batmis, bwa, bowtie2, Columba); required
#   BENCH_WORK  the paper benchmark's work directory: its indexes are linked (index_from)
#   STEPS       steps to run (default: all of them, in order)
#   SETS, KIND, TOOL, THREADS   the selection of `run`, `compare` (SETS) and `list`: read sets
#               (comma-separated), correct|timing, a tool regular expression, timing thread counts
# Each step skips what exists, so the job can be resubmitted after a time limit.
#   sbatch --export=ALL,EDIT_TOOLS=/path/to/tools benchmark/edit_score/edit_score.sbatch
#   sbatch --export=ALL,EDIT_TOOLS=...,STEPS=run,SETS=sim_human_indel,real_hg002 benchmark/edit_score/edit_score.sbatch
set -euo pipefail
# Slurm runs a copy of this script from its spool directory, so find edit_score.py from the
# submit directory: the repository root or benchmark/edit_score itself.
SUB=${SLURM_SUBMIT_DIR:-$(pwd)}
HERE=
for d in "$SUB" "$SUB/benchmark/edit_score" "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; do
    [ -f "$d/edit_score.py" ] && { HERE=$d; break; }
done
[ -n "$HERE" ] || { echo "edit_score.py not found: submit from the repository root or benchmark/edit_score" >&2; exit 1; }
export EDIT_WORK=${EDIT_WORK:-/tmp/$USER/edit_score}
: "${EDIT_TOOLS:?set EDIT_TOOLS to the build_tools.sh prefix}"
mkdir -p "$EDIT_WORK"
echo "node $(hostname), $(nproc) CPUs, $(lscpu | sed -n 's/^Model name: *//p')" >&2
es() { python3 "$HERE/edit_score.py" -c "$HERE/config_hpc.yaml" "$@"; }
SEL=(${SETS:+--set "$SETS"} ${TOOL:+--tool "$TOOL"} ${THREADS:+--threads "$THREADS"})
for step in ${STEPS:-fetch build reads index truth run compare report}; do
    case $step in
        run)
            if [ -n "${KIND:-}" ]; then
                es run "${SEL[@]}" --kind "$KIND"
            else
                es run "${SEL[@]}" --kind correct
                es run "${SEL[@]}" --kind timing
            fi ;;
        compare) es compare ${SETS:+--set "$SETS"} ;;
        list) es list "${SEL[@]}" ${KIND:+--kind "$KIND"} ;;
        *) es "$step" ${SETS:+--set "$SETS"} ;;
    esac
done
