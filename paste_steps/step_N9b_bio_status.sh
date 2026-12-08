#!/bin/bash
# Step N9b: print the N9 results now (no waiting); run it again later
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
$PY -B $P/WORK/ONLINE_NEST_R1/n9_bio.py status 2>&1 | cut -c1-600
