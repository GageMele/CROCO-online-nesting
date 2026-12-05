#!/bin/bash
# Step N5b: print the N5 results now (no waiting); run it again later for more
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
$PY -B $P/WORK/ONLINE_NEST_R1/n5_fix.py status 2>&1 | cut -c1-600
