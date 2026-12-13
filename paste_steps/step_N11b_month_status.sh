#!/bin/bash
# Step N11b: N11 job states, progress, daily current tables and the comparison (reads logs only; no analysis on the login node)
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
$PY -B $P/WORK/ONLINE_NEST_R1/n11_month.py status 2>&1 | cut -c1-500
