#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-only
# Run examples/distributed with a real Slurm: a controller and two compute nodes,
# each in its own container of this machine. Needs Docker and the built wheels.
#   bash scripts/check_slurm.sh DIST
# This checks the scheduler path and agreement between nodes, not a real network.
set -euo pipefail
dist=$(realpath "$1")
repo=$(realpath "$(dirname "$0")/..")
id=lisa-noise-slurm-$$
clean() { docker rm -f "$id-ctl" "$id-n1" "$id-n2" >/dev/null 2>&1 || true
          docker volume rm "$id" >/dev/null 2>&1 || true; docker network rm "$id" >/dev/null 2>&1 || true
          docker image rm "$id" >/dev/null 2>&1 || true; }
trap clean EXIT
docker build -q -t "$id" -f - "$dist" <<'D' >/dev/null
FROM ubuntu:24.04
RUN apt-get update -qq && DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends python3-venv slurm-wlm munge >/dev/null
COPY *.whl /dist/
RUN python3 -m venv /opt/noise && /opt/noise/bin/pip install -q --no-deps /dist/gw_*.whl /dist/lisa_noise-*.whl /dist/lisa_noise_native-*-cp312-*.whl && /opt/noise/bin/pip install -q "numpy>=1.26,<3"
RUN useradd -m user && head -c 1024 /dev/urandom > /etc/munge/munge.key && chown munge /etc/munge/munge.key && chmod 400 /etc/munge/munge.key && mkdir -p /run/munge /var/spool/slurm /var/spool/slurmd && chown munge /run/munge
RUN printf '%s\n' ClusterName=test SlurmctldHost=ctl SlurmUser=root StateSaveLocation=/var/spool/slurm SlurmdSpoolDir=/var/spool/slurmd ProctrackType=proctrack/linuxproc TaskPlugin=task/none SelectType=select/cons_tres SelectTypeParameters=CR_Core ReturnToService=2 SlurmdParameters=config_overrides 'NodeName=n[1-2] CPUs=2 RealMemory=2000 State=UNKNOWN' 'PartitionName=test Nodes=ALL Default=YES MaxTime=10 State=UP' > /etc/slurm/slurm.conf && echo CgroupPlugin=cgroup/v1 > /etc/slurm/cgroup.conf
D
docker network create "$id" >/dev/null
docker volume create "$id" >/dev/null
for h in ctl n1 n2; do
    daemon=slurmd; [ $h = ctl ] && daemon=slurmctld
    docker run -d --init --name "$id-$h" --hostname $h --network "$id" --network-alias $h \
        -v "$id:/shared" -v "$repo/examples/distributed:/opt/example:ro" "$id" \
        bash -c "su munge -s /bin/bash -c /usr/sbin/munged && exec $daemon -D" >/dev/null
done
docker exec "$id-ctl" chown user /shared
as_user() { docker exec -u user -w /shared -e PYTHON=/opt/noise/bin/python "$id-ctl" "$@"; }
for _ in $(seq 60); do [ "$(docker exec "$id-ctl" sinfo -h -N -t idle -o %N 2>/dev/null | wc -l)" = 2 ] && break; sleep 1; done
docker exec "$id-ctl" sinfo --version
docker exec "$id-ctl" sinfo
csd="/opt/noise/bin/python /opt/example/correlated_csd.py"
as_user $csd prepare run --bins 400003 --spacing-hz 3e-7 --tasks 6
as_user bash /opt/example/slurm.sh run
for _ in $(seq 120); do [ -z "$(docker exec "$id-ctl" squeue -h)" ] && break; sleep 1; done
as_user bash -c 'tail -qn 1 run/logs/*.out'
[ "$(as_user bash -c 'grep -ho "on n[12]" run/logs/*.out | sort -u | wc -l')" = 2 ] || { echo "one node did nothing" >&2; exit 1; }
# The same computation as a single task must give the same bytes.
as_user $csd prepare one --bins 400003 --spacing-hz 3e-7 --tasks 1
as_user $csd task one 0
as_user $csd merge one
as_user cmp run/csd.c128 one/csd.c128
echo "slurm, two nodes: identical to the single task"
