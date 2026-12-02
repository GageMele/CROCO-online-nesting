#!/bin/bash
# Step N3f: wait for the two N3e 1-day runs, then show results, checks and where the fast currents are
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python; D=$P/WORK/ONLINE_NEST_R1/n3_smoke/day1
J=$($PY -c "import json; print(','.join(json.load(open('$D/jobs.json')).values()))" 2>/dev/null)
if [ -n "$J" ]; then echo "waiting until jobs $J are done (checks every 2 minutes; Ctrl+C stops the wait, the jobs keep going)"
  while [ -n "$(squeue -h -j $J 2>/dev/null)" ]; do sleep 120; done; fi
$PY -B $P/WORK/ONLINE_NEST_R1/n3e_day.py status 2>&1 | cut -c1-1000
