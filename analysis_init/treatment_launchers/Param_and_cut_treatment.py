import subprocess
import sys

from analysis_init.file_makers.Param_cut import param_write
from analysis_init.file_makers.Cut_apply import cut_apply
from analysis_init.file_makers.Event_plots import plots_event

out_path = sys.argv[1]


# -------------------------------- Run SWF first -----------------------------------------

# CHANGE TO THE PATH OF YOUR PTREND RECONSTRUCTION
subprocess.run(["python", "/pbs/home/j/jlavoisier/Reconstruction/PTREND/recons.py", "0", out_path])
subprocess.run(["python", "/pbs/home/j/jlavoisier/Reconstruction/PTREND/recons.py", "1", out_path])

# -------------------------------- Then run the cuts -----------------------------------------
param_write(out_path)

# -------------------------------- Finally launch the treatment -----------------------------------------

cut_apply(out_path)

# -------------------------------- For the left events, launch plots -----------------------------------------

plots_event(out_path)