#!/bin/bash
# Step N10b: N10 job states, timings and the comparison (reads logs only; no analysis on the login node)
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
$PY -B $P/WORK/ONLINE_NEST_R1/n10_dt.py status 2>&1 | cut -c1-500
