import subprocess
import sys
sys.path.append('/pbs/home/j/jlavoisier/proceeding_data')

from analysis_init.file_makers.Extract_CD import extract_CD
from analysis_init.file_makers.Extract_UD import extract_UD
from analysis_init.file_makers.Param_cut import param_write
from analysis_init.file_makers.Cut_apply import cut_apply
from analysis_init.file_makers.Event_plots import plots_event

fpath = sys.argv[1]

output_repertory = "/sps/grand/jlavoisier/output/data_treatment"

if "CD" in fpath :
    print("CD file detected, running Extract_CD.py ...")
    extract_CD(fpath)

    fname = fpath.split('/')[-1]
    date = fname.split('_')[1] + '_' + fname.split('_')[2]
    year = date[0:4]
    month = date[4:6]

    out_path = output_repertory + '/' + year + '/' + month + '/' + fname

elif "UD" in fpath :   
    print("UD file detected, running Extract_UD.py ...")
    extract_UD(fpath)

    fname = fpath.split('/')[-1]
    date = fname.split('_')[1] + '_' + fname.split('_')[2]
    year = date[0:4]
    month = date[4:6]

    out_path = output_repertory + '/' + year + '/' + month + '/' + fname

elif "MD" in fpath :
    print("MD file detected, aborting ...")
    sys.exit()



# -------------------------------- Run SWF first -----------------------------------------

subprocess.run(["python", "/pbs/home/j/jlavoisier/Reconstruction/PTREND/recons.py", "0", out_path])
subprocess.run(["python", "/pbs/home/j/jlavoisier/Reconstruction/PTREND/recons.py", "1", out_path])

# -------------------------------- Then run the cuts -----------------------------------------

# subprocess.run(["python", "/pbs/home/j/jlavoisier/proceeding_data/analysis_init/file_makers/Param_cut.py", out_path])
param_write(out_path)

# -------------------------------- Finally launch the treatment -----------------------------------------

# subprocess.run(["python", "/pbs/home/j/jlavoisier/proceeding_data/analysis_init/file_makers/Cut_apply.py", out_path])
cut_apply(out_path)

# -------------------------------- For the left events, launch plots -----------------------------------------

# subprocess.run(["python", "/pbs/home/j/jlavoisier/proceeding_data/analysis_init/file_makers/Event_plots.py", out_path])
plots_event(out_path)