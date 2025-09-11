import grand.dataio.root_trees as rt
import numpy as np
import matplotlib.pyplot as plt
from glob import glob
import os.path
import matplotlib as mpl
import warnings
import sys


import sys
# sys.path.append('/pbs/home/j/jlavoisier/')

from basics.imported_fcts import time_of_coinc, polar_coord_of_coinc, chi2_SWF, pos_eV_eB
import basics.cut_parameters as cut_params

"""
this code extracts the parameters calculated in the previous analysis step
and applies cuts to select good quality events

Outputs: 
- a file with inputs of events passing all cuts
- a file of boolean indicating the cuts passed or not by each event
"""

# ----------------------------------- Parameters -----------------------------------------

cuts_applied = np.array([cut_params.zenith_apply, cut_params.cluster_apply, cut_params.polarization_apply, cut_params.chi2_SWF_apply])
cuts_applied_str = ['Zenith cut', 'Clustering cut', 'Polarization cut', 'Chi2 cut SWF']
cuts_param_str = np.array([f'{cut_params.theta_min*180/np.pi:.1f} deg - {cut_params.theta_max*180/np.pi:.1f} deg',
                           f'delta_t = {cut_params.cluster_time_window} s; delta_theta= {cut_params.cluster_space_window*180/np.pi:.1f} deg',
                           f'pol cut = {cut_params.pol_cut}',
                           f'chi2 max cut = {cut_params.chi2_max_cut}'])

def cut_apply(fpath) :
    """
    Main function of the script
    Entry :
        fpath : path to the directory containing the files created by the Param_cut script
    Output :
        creates two files in the same directory :
        - List_events_passing_all_cuts.txt : list of events passing all cuts, with some of their parameters
        - Cuts_passed.txt : boolean table indicating which event passed which cut
    """
    fname = fpath.split('/')[-1]
    # date = fname.split('_')[0] + '_' + fname.split('_')[1]
    # year = date[0:4]
    # month = date[4:6]
    # RUN_number = fname.split('_')[3]
    # RUN_part = fname.split('_')[4]

    print(fname)

    rec_coinc = np.loadtxt(fpath + '/Rec_coinctable.txt')
    if np.shape(np.shape(rec_coinc))[0] != 2 :
        rec_coinc = rec_coinc.reshape((1,np.shape(rec_coinc)[0]))

    DU_id = np.loadtxt(fpath + '/DU_id.txt', dtype='str')
    if np.shape(np.shape(DU_id))[0] != 2 :
        DU_id = DU_id.reshape((1,np.shape(DU_id)[0]))

    cut_param = np.loadtxt(fpath + '/Recons_param_table.txt') # file where are stored the parameters on which we cut
    if np.shape(np.shape(cut_param))[0] != 2 :
        cut_param = cut_param.reshape((1,np.shape(cut_param)[0]))

    SWF_pos = np.loadtxt(fpath + '/Rec_sphere_wave_recons.txt') # file where are stored the SWF reconstruction results
    if np.shape(np.shape(SWF_pos))[0] != 2 :
        SWF_pos = SWF_pos.reshape((1,np.shape(SWF_pos)[0]))

    SWF_x = SWF_pos[:,4]
    SWF_y = SWF_pos[:,5]
    SWF_z = SWF_pos[:,6]

    list_nb_coinc, counts = np.unique(rec_coinc[:,1], return_counts=True) # list_nb_coinc is only an arange list, but counts contains the number of triggered DUs each coincidence has
    nb_coinc = len(list_nb_coinc)

    # Cluster tables
    mask_cluster = np.full((3, nb_coinc), False)
    cluster = np.full(nb_coinc, 1) # list containing the clustering algorithm result over events

    time_event = time_of_coinc(rec_coinc)
    phi_coinc, theta_coinc = polar_coord_of_coinc(cut_param)

    # ----------------------------------- Zenith cut -----------------------------------------
    if cut_params.zenith_apply :
        zenith = np.int32((theta_coinc >= cut_params.theta_min) & (theta_coinc <= cut_params.theta_max))

    # ----------------------------------- Clustering algorithm -----------------------------------------
    if cut_params.cluster_apply :
        for i in range(nb_coinc) :
            mask_cluster[0] = (np.abs(time_event - time_event[i]) <= cut_params.cluster_time_window)
            mask_cluster[1] = (np.abs(phi_coinc - phi_coinc[i]) <= cut_params.cluster_space_window)
            mask_cluster[2] = (np.abs(theta_coinc - theta_coinc[i]) <= cut_params.cluster_space_window)
            
            mask_tot = np.all(mask_cluster, axis=0)

            if np.sum(mask_tot) >=2 :
                cluster[i] = 0 # 0 -> in a cluster; 1 -> loner (which we want !)
    
    # ----------------------------------- Polarization algorithm -----------------------------------------
    if cut_params.polarization_apply :
        list_eV_eB = np.array([]) # list containing the scalar product between e_V and B_geo for each event

        for i in range(nb_coinc) : # loop over all coincidence events
            polar_event_i = cut_param[cut_param[:,1] == i][:,pos_eV_eB]
            med_polar = np.median(np.abs(polar_event_i[polar_event_i != 2])) # we take the median of the polarization of the antennas that detected the event (we ignore the antennas that did not detect anything, which have polarization = 2)
            list_eV_eB = np.append(list_eV_eB, med_polar)
        
        polar = np.int32((list_eV_eB <= cut_params.pol_cut))

    # ----------------------------------- Chi2 cut SWF -----------------------------------------
    if cut_params.chi2_SWF_apply :
        list_chi2_SWF = chi2_SWF(cut_param)
        chi2_SWF_indic = np.int32((list_chi2_SWF <= cut_params.chi2_max_cut))

    # ----------------------------------- Save outputs -----------------------------------------
    cuts = np.array([np.arange(nb_coinc), zenith, cluster, polar, chi2_SWF_indic])
    np.savetxt(fpath + '/Cuts_passed.txt', cuts.T, fmt='%d', header='# Columns : zenith cut; cluster cut; polarization cut; chi2 cut SWF')


    mask_all_cuts = np.all(cuts.T[:,1:], axis=1)


    with open(fpath + '/List_events_passing_all_cuts.txt', 'w') as f:
        f.write('# Cuts applied: ')
        for j in range(len(cuts_applied)) :
            if cuts_applied[j] :
                f.write(f'{cuts_applied_str[j]} : {cuts_param_str[j]} -- ')
        f.write('\n')
        f.write('# File_name -- index_in_root_file -- index_in_rec_coinc_file -- nb_DU -- phi_coinc -- theta_coinc -- SWF_x -- SWF_y -- SWF_z -- polarization -- chi2_SWF\n')
        for i in range(nb_coinc) :
            if mask_all_cuts[i] :
                print("Event ", i, " passes all cuts")
                index_event = np.int32(DU_id[rec_coinc[:,1] == i][0,4])
                f.write(f"{fname} {index_event} {i} {counts[i]} {phi_coinc[i]} {theta_coinc[i]} {SWF_x[i]} {SWF_y[i]} {np.sign(np.pi-theta_coinc[i])*np.abs(SWF_z[i])} {list_eV_eB[i]} {list_chi2_SWF[i]}\n")

if __name__ == "__main__":
    cut_apply(sys.argv[1])