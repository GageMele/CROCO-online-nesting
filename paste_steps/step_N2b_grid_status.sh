P=/ibex/project/c2383/CROCO_SETUP; PY=$P/ENVS/croco_pyenv/bin/python; O=$P/BUILDS/CROCO_PARENT_D0/GATE3U_EXACT_RESTART_R4_MPI96_12X8/52219017/SOURCE/OCEAN
$PY -B $P/WORK/ONLINE_NEST_R1/n2_grids.py status 2>&1 | cut -c1-400
echo "===== zoom.F: when are children initialised from the parent?"; sed -n 320,488p $O/zoom.F | grep -v "^ *$" | cut -c1-120
echo "===== get_tides / frc reading on children"; grep -n -i -E "agrif|frcname|tide" $O/get_tides.F | head -15; grep -n -B3 -A3 "call get_tides" $O/main.F $O/zoom.F | head -20
