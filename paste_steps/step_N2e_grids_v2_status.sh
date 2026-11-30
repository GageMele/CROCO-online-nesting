P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python
$PY -B $P/WORK/ONLINE_NEST_R1/n2_grids_v2.py status 2>&1 | cut -c1-1200
