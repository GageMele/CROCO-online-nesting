#!/bin/bash
# Step N6b: print the N6 results now (no waiting); run it again later for more
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
$PY -B $P/WORK/ONLINE_NEST_R1/n6_mix.py status 2>&1 | cut -c1-600
