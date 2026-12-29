#!/bin/bash
# Step N13b: N13 job states, progress, daily current tables and the comparison with N11 dt25 (reads logs only)
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
$PY -B $P/WORK/ONLINE_NEST_R1/n13_d1split.py status 2>&1 | cut -c1-500
