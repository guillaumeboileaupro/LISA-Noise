#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-only
# Submit the tasks of a prepared run as a Slurm array, then the merge.
#   PYTHON=/path/to/venv/bin/python bash slurm.sh RUN [sbatch options of the tasks]
# RUN and PYTHON must be visible from the compute nodes.
set -euo pipefail
run=$(realpath "$1"); shift
here=$(dirname "$(realpath "$0")")
python=$(command -v "${PYTHON:-python3}")
tasks=$("$python" -c 'import json,sys; print(len(json.load(open(sys.argv[1]))["edges"])-1)' "$run/plan.json")
mkdir -p "$run/logs"
export CSD_PYTHON=$python CSD_SCRIPT=$here/correlated_csd.py CSD_RUN=$run
array=$(sbatch --parsable --job-name=csd --array=0-$((tasks-1)) --cpus-per-task=2 --mem=1G --time=00:10:00 \
    --output="$run/logs/%a.out" --export=ALL "$@" <<'JOB'
#!/bin/bash
exec "$CSD_PYTHON" "$CSD_SCRIPT" task "$CSD_RUN" "$SLURM_ARRAY_TASK_ID" --workers "$SLURM_CPUS_PER_TASK"
JOB
)
merge=$(sbatch --parsable --job-name=csd-merge --dependency=afterok:"${array%%;*}" --kill-on-invalid-dep=yes \
    --mem=1G --time=00:10:00 --output="$run/logs/merge.out" --export=ALL <<'JOB'
#!/bin/bash
exec "$CSD_PYTHON" "$CSD_SCRIPT" merge "$CSD_RUN"
JOB
)
echo "tasks ${array%%;*}, merge ${merge%%;*}"
