#!/bin/bash
# Step N12b: N12 job states, progress, the daily current table and the comparison with N11 dt25 (reads logs only)
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
$PY -B $P/WORK/ONLINE_NEST_R1/n12_d1nudge.py status 2>&1 | cut -c1-500
