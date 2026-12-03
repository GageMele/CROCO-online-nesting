#!/bin/bash
# Step N4f: print the timing table now (no waiting); run it again later for more results
P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
squeue --me -h -o "%.10i %.16j %.3t %.12M %R" | grep ONEST_ || echo "no ONEST jobs left in the queue"
$PY -B $P/WORK/ONLINE_NEST_R1/n4_bench.py rstatus 2>&1 | cut -c1-600
