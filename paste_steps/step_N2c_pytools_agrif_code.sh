P=/ibex/project/c2383/CROCO_SETUP; G=$P/WORK/ONLINE_NEST_R1/grids; M=$P/TOOLS/CROCO_PARENT_D0/GATE2F_R4_PROJ_RUNTIME/50434771/croco_pytools/prepro/Modules
echo "===== job log (make_grid output tails)"; head -c 6000 $G/slurm_56773114.out
echo; echo "===== full review"; cat $G/grid_review.json | head -c 7000
echo; echo "===== easygrid.AGRIFgrid"; sed -n 405,540p $M/easygrid.py
echo "===== grid_tools AGRIF part"; sed -n 80,125p $M/grid_tools.py
echo "===== hmin / parent handling"; grep -n -i -E "hmin|prt_grd|parent" $M/grid_tools.py $M/crocogrid.py $M/easygrid.py | head -60
