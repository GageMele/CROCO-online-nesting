#!/bin/bash
# Step N3d: wait for the three N3c variant runs, then show their results
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python; V=$P/WORK/ONLINE_NEST_R1/n3_smoke/variants
J=$($PY -c "import json; print(','.join(json.load(open('$V/jobs.json')).values()))" 2>/dev/null)
if [ -n "$J" ]; then echo "waiting until jobs $J are done (checks every 2 minutes; Ctrl+C stops the wait, the jobs keep going)"
  while [ -n "$(squeue -h -j $J 2>/dev/null)" ]; do sleep 120; done; fi
$PY -B $P/WORK/ONLINE_NEST_R1/n3c_variants.py status 2>&1 | cut -c1-1000
