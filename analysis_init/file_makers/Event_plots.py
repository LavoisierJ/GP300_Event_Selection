# from grand.grandlib_classes.grandlib_classes import *
import grand.dataio.root_trees as rt
import numpy as np
import matplotlib.pyplot as plt
from glob import glob
import os.path
import matplotlib as mpl
import warnings
import sys
import subprocess
# from scipy.fft import rfftfreq, rfft, irfft
# from grand import ECEF, Geodetic, GRANDCS, LTP

from PWF_reconstruction.recons_PWF import PWF_semianalytical, cov_matrix, angular_error
from PWF_reconstruction.utils import create_times

import sys
sys.path.append('/pbs/home/j/jlavoisier/proceeding_data/')

# from basics.imported_fcts import sigma_time_antennas, B_geo_dict, polar_scalar_product, c_light
from basics.save_figs import direction_arrival, polar_distrib, trace_freq, trace_zoom, footprint, delay_plots_SWF
import basics.cut_parameters as cut_params


cuts_applied = np.array([cut_params.zenith_apply, cut_params.cluster_apply, cut_params.polarization_apply, cut_params.chi2_SWF_apply])
cuts_applied_str = ['Zenith cut', 'Clustering cut', 'Polarization cut', 'Chi2 cut SWF']
cuts_param_str = np.array([f'{cut_params.theta_min*180/np.pi:.1f} deg - {cut_params.theta_max*180/np.pi:.1f} deg',
                           f'delta_t = {cut_params.cluster_time_window} s; delta_theta= {cut_params.cluster_space_window*180/np.pi:.1f} deg',
                           f'pol cut = {cut_params.pol_cut}',
                           f'chi2 max cut = {cut_params.chi2_max_cut}'])

#PWF_semianalytical gives angles in radians

def plots_event(fpath) :
    # The code is optimized for fpath reaching the repertory created by GP13_UD_T3_offline.py.
    fname = fpath.split('/')[-1]
    date = fname.split('_')[1] + '_' + fname.split('_')[2]
    year = date[0:4]
    month = date[4:6]
    
    # RUN_number = fname.split('_')[3]
    # RUN_part = fname.split('_')[4]
    print(fname)

    try :
        list_outliers = np.loadtxt(f'{fpath}/List_events_passing_all_cuts.txt', dtype='str')
    except :
        print("No outliers detected, aborting ...")
        sys.exit()
    
    
    date = fname.split('_')[1] + '_' + fname.split('_')[2]

    if np.shape(np.shape(list_outliers))[0] != 2 :
        list_outliers = list_outliers.reshape((1,np.shape(list_outliers)[0]))
    
    print("Number of outliers to plot :", len(list_outliers))

    list_index_event_root = np.int32(list_outliers[:,1])
    list_index_event_rec_coinc = np.int32(list_outliers[:,2])

    rec_coinc = np.loadtxt(fpath + "/Rec_coinctable.txt")
    if np.shape(np.shape(rec_coinc))[0] != 2 :
        rec_coinc = rec_coinc.reshape((1,np.shape(rec_coinc)[0]))

    DU_id = np.loadtxt(fpath + "/DU_id.txt", dtype='str')
    if np.shape(np.shape(DU_id))[0] != 2 :
        DU_id = DU_id.reshape((1,np.shape(DU_id)[0]))

    param_table = np.loadtxt(fpath + "/Recons_param_table.txt")
    if np.shape(np.shape(param_table))[0] != 2 :
        param_table = param_table.reshape((1,np.shape(param_table)[0]))

    
    file_root = rt.DataFile(f'/sps/grand/data/gp80/GrandRoot/{year}/{month}/{fname}')


    for outlier_view in range(len(list_index_event_rec_coinc)) :
        print(outlier_view)
        
        mask_event = (rec_coinc[:,1] == list_index_event_rec_coinc[outlier_view])
        nb_DU_outlier = np.int32(list_outliers[outlier_view,3])

        rec_coinc_outlier = rec_coinc[mask_event]
        DU_id_outlier = DU_id[mask_event]
        param_table_outlier = param_table[mask_event]

        root_index = int(list_index_event_root[outlier_view])


        out_fig_path = f'/sps/grand/jlavoisier/output/data_treatment/fig/{year}/{month}/{fname}/{root_index}'
        os.makedirs(out_fig_path, exist_ok=True)

        # ------- Arrival PWF
        PWF_coord = np.array([np.float32(list_outliers[outlier_view,5]),
                              np.float32(list_outliers[outlier_view,4])])
        direction_arrival(out_fig_path,
                          root_index,
                          date,
                          PWF_coord
                          )
        print("PWF direction plot done")

        # ------ Polar

        polar_distrib(out_fig_path,
                      root_index,
                      date,
                      param_table_outlier[:,7])
        print("Polar plot done")

        # ------ Trace freq
        list_traces_outlier = np.zeros((nb_DU_outlier, 3, 1024), dtype=int)
        list_du_id_outlier = np.zeros(nb_DU_outlier)
        list_channel_outlier = np.array([])

        for i in range(nb_DU_outlier) :
            print(i)
            file_root.tadc.get_entry(np.int32(DU_id_outlier[i,4]))
            file_root.trawvoltage.get_entry(np.int32(DU_id_outlier[i,4]))

            ch = DU_id_outlier[i,0]
            if ch == 'X' :
                channel = 0
            else :
                channel = 1
            list_channel_outlier = np.append(list_channel_outlier, channel)
            list_traces_outlier[i][0] = file_root.trawvoltage.trace_ch[int(DU_id_outlier[i,5])][1]
            list_traces_outlier[i][1] = file_root.trawvoltage.trace_ch[int(DU_id_outlier[i,5])][2]
            list_traces_outlier[i][2] = file_root.trawvoltage.trace_ch[int(DU_id_outlier[i,5])][3]

            list_du_id_outlier[i] = file_root.trawvoltage.du_id[int(DU_id_outlier[i,5])]


        trace_freq(out_fig_path,
                   root_index,
                   date,
                   list_traces_outlier,
                   list_du_id_outlier,
                   list_channel_outlier
                   )
        print("Trace freq plot done")

        # ------ Trace zoom
        
        trace_zoom(out_fig_path,
                   root_index,
                   date,
                   list_traces_outlier,
                   list_du_id_outlier
                   )

        # ------ Footprint
        
        list_antennas_xyz = np.loadtxt(f'/sps/grand/jlavoisier/output/GP13_T3_offline/{year}/{month}/list_antennas_GP80_xyz_origin_DAQ_{year}{month}.txt')

        footprint(out_fig_path,
                  root_index,
                  date,
                  list_antennas_xyz,
                  rec_coinc_outlier[:,2],
                  rec_coinc_outlier[:,3],
                  list_du_id_outlier,
                  PWF_coord,
                  SWF_coord=np.float32(list_outliers[outlier_view,6:9]),
                  chi2_SWF_delay=np.float32(list_outliers[outlier_view,10])
                  )
        print("Footprint plot done")


        # ------ Delay Plots

        delay_plots_SWF(out_fig_path,
                        root_index,
                        date,
                        list_antennas_xyz,
                        list_du_id_outlier,
                        rec_coinc_outlier[:,2],
                        SWF_coord=np.float32(list_outliers[outlier_view,6:9]),
                        chi2_SWF_delay=np.float32(list_outliers[outlier_view,10])
                        )
        print("Delay plots SWF done")

        # ---------- Write the parameters used to get the event

        with open(f'{out_fig_path}/Parameters_used.txt', 'w') as f :
            for j in range(len(cuts_applied)) :
                if cuts_applied[j] :
                    f.write(f'{cuts_applied_str[j]} : {cuts_param_str[j]} \n')
            f.write("\n")
            f.write("Info event :\n")
            f.write(f"Event {root_index} in {fname} with {nb_DU_outlier} antennas\n")
            f.write(f"Reconstructed by PWF at phi = {list_outliers[outlier_view,4]} deg, theta = {list_outliers[outlier_view,5]} deg\n")
            f.write(f"Polarization of antennas : {param_table_outlier[:,7]}\n")


        print("------------------------------------------")


if __name__ == "__main__":
    plots_event(sys.argv[1])

        