#!/bin/bash
# Step N8b: print the N8 results now (no waiting); run it again later
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
$PY -B $P/WORK/ONLINE_NEST_R1/n8_nudge.py status 2>&1 | cut -c1-600
