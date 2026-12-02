#!/bin/bash
# Step N4b: wait for the N4a layout builds, then show which built
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python; N4=$P/WORK/ONLINE_NEST_R1/n4_bench
J=$($PY -c "import json; print(','.join(json.load(open('$N4/builds.json')).values()))" 2>/dev/null)
if [ -n "$J" ]; then echo "waiting until builds $J are done (checks every 2 minutes; Ctrl+C stops the wait, the jobs keep going)"
  while [ -n "$(squeue -h -j $J 2>/dev/null)" ]; do sleep 120; done; fi
$PY -B $P/WORK/ONLINE_NEST_R1/n4_bench.py status 2>&1 | cut -c1-600
