#!/bin/bash
#SBATCH --job-name=edit_score
#SBATCH --exclusive
#SBATCH --nodes=1
#SBATCH --time=48:00:00
#SBATCH --output=edit_score_%j.log
# The edit/score test suite on one reserved node (config_hpc.yaml): data, indexes, referee, runs, report.
#   EDIT_WORK   node-local scratch (genomes, indexes, reads, truth, runs); default /tmp/$USER/edit_score
#   EDIT_TOOLS  the PREFIX of benchmark/paper/build_tools.sh (bwa, bowtie2, Columba); required
#   STEPS       steps to run (default: all of them, in order)
# Each step skips what exists, so the job can be resubmitted after a time limit.
#   sbatch --export=ALL,EDIT_TOOLS=/path/to/tools benchmark/edit_score/edit_score.sbatch
set -euo pipefail
HERE=${SLURM_SUBMIT_DIR:-$(pwd)}/benchmark/edit_score
[ -f "$HERE/edit_score.py" ] || HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export EDIT_WORK=${EDIT_WORK:-/tmp/$USER/edit_score}
: "${EDIT_TOOLS:?set EDIT_TOOLS to the build_tools.sh prefix}"
mkdir -p "$EDIT_WORK"
echo "node $(hostname), $(nproc) CPUs, $(lscpu | sed -n 's/^Model name: *//p')" >&2
for step in ${STEPS:-fetch build reads index truth}; do
    python3 "$HERE/edit_score.py" -c "$HERE/config_hpc.yaml" "$step"
done
if [ -z "${STEPS:-}" ]; then
    python3 "$HERE/edit_score.py" -c "$HERE/config_hpc.yaml" run --kind correct
    python3 "$HERE/edit_score.py" -c "$HERE/config_hpc.yaml" run --kind timing
    python3 "$HERE/edit_score.py" -c "$HERE/config_hpc.yaml" compare
    python3 "$HERE/edit_score.py" -c "$HERE/config_hpc.yaml" report
fi
