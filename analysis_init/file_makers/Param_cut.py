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
# sys.path.append('/pbs/home/j/jlavoisier/')

from basics.imported_fcts import sigma_time_antennas, B_geo_dict, polar_scalar_product, c_light, pos_time


def param_write(fpath) :
    """
    Main function of the script
    Entry :
        fpath : path to the directory containing the files created by the Extract_CD or Extract_UD script
    Output :
        creates a file Recons_param_table.txt in the same directory, containing for each event :
        - LineNumber : number of the line in the Rec_coinctable file
        - EventID : identification number of the event (same as in Rec_coinctable)
        - PWF_phi : azimuthal angle reconstructed by the PWF method (in radians)
        - PWF_theta : zenith angle reconstructed by the PWF method (in radians)
        - PWF_error : angular error of the PWF reconstruction (in radians)
        - chi2 : chi2 of the PWF reconstruction
        - chi2_SWF : chi2 of the SWF reconstruction
        - e_V.e_B : median of the scalar product between the electric field vector and the  geomagnetic field vector, for all antennas that detected the event
        - k.e_V : median of the scalar product between the arrival direction and the electric field vector, for all antennas that detected the event
        - time_pulse : median of the time duration of the pulse, for all antennas that detected the event (in nanoseconds)
    """

    # The code is optimized for fpath reaching the repertory created by Extract_*.py.
    fname = fpath.split('/')[-1]
    date = fname.split('_')[1] + '_' + fname.split('_')[2]
    year = date[0:4]
    month = date[4:6]
    
    # RUN_number = fname.split('_')[3]
    # RUN_part = fname.split('_')[4]
    print(fname)

    # -------------------------------- Run CD analysis -----------------------------------------

    root_path = glob('/sps/grand/data/gp80/GrandRoot/'+ year + '/' + month + f'/*{fname}*')[0]

    B_geo = B_geo_dict[np.int32(year+month)]

    rec_coinc = np.loadtxt(fpath + '/Rec_coinctable.txt')
    if np.shape(np.shape(rec_coinc))[0] != 2 :
        rec_coinc = rec_coinc.reshape((1,np.shape(rec_coinc)[0]))

    DU_id = np.loadtxt(fpath + '/DU_id.txt', dtype='str')
    if np.shape(np.shape(DU_id))[0] != 2 :
        DU_id = DU_id.reshape((1,np.shape(DU_id)[0]))

    coord_ants = np.loadtxt(fpath + '/Coord_antennas.txt')
    if np.shape(np.shape(coord_ants))[0] != 2 :
        coord_ants = coord_ants.reshape((1,np.shape(coord_ants)[0]))

    SWF_pos_file = np.loadtxt(fpath + '/Rec_sphere_wave_recons.txt')
    if np.shape(np.shape(SWF_pos_file))[0] != 2 :
        SWF_pos_file = SWF_pos_file.reshape((1,np.shape(SWF_pos_file)[0]))

    SWF_time_file = np.loadtxt(fpath + '/Rec_sphere_time.txt')
    if np.shape(np.shape(SWF_time_file))[0] != 2 :
        SWF_time_file = SWF_time_file.reshape((1,np.shape(SWF_time_file)[0]))


    SWF_x = SWF_pos_file[:,4]
    SWF_y = SWF_pos_file[:,5]
    SWF_z = SWF_pos_file[:,6]

    file_CD = rt.DataFile(root_path)

    list_nb_coinc, counts = np.unique(rec_coinc[:,1], return_counts=True) # list_nb_coinc is only an arange list, but counts contains the number of triggered DUs each coincidence has
    nb_coinc = len(list_nb_coinc)

    n_event = file_CD.tadc.get_number_of_entries()
    print("Nombre de coincidences : ", n_event)

    print(counts)

    # lists to calculate PWF
    theta_coinc = np.array([])
    phi_coinc = np.array([])
    list_err_PWF = np.array([])

    # lists to measure e_V . e_B and k . e_V
    list_traces = np.zeros((3, 1024), dtype=int)
    list_eV_eB = np.array([])
    list_k_eV = np.array([])

    # list containing all the time pulses of the signals taken
    time_pulse_event = np.array([])

    # list containing the chi2 of the PWF reconstruction
    chi2_run = np.array([])

    # list containing the chi2 of the SWF reconstruction
    chi2_SWF_run = np.array([])


    for i in range(nb_coinc) : # loop over all coincidence events
        entry_nb = np.int32(DU_id[rec_coinc[:,1]==list_nb_coinc[i]][:,4])

        print('----------------')
        print(i, np.unique(entry_nb))
        print("Antennas triggered : ", counts[i])

        info = rec_coinc[rec_coinc[:,1]==list_nb_coinc[i]]
        x_ants = coord_ants[np.int32(info[:,0])][:,1:]
        t_ants = info[:,pos_time]
        theta, phi = PWF_semianalytical(x_ants, t_ants)

# ----------------------------- Constructing the error of the PWF reconstruction ------------------------

        k = np.array([-np.sin(theta)*np.cos(phi), -np.sin(theta)*np.sin(phi), -np.cos(theta)]) # reconstructing the arrival vector in the direct basis (+N,+W,+Z)
        T_theo = create_times(x_ants,
                              k,
                              0)
        sigma = np.std(T_theo - t_ants)
        print("theta, phi = ", theta*180/np.pi, phi*180/np.pi)
        try :
            cov = cov_matrix(theta, phi,
                            x_ants,
                            sigma)
            err = angular_error(theta, cov)
            if np.isnan(err) :
                err = 1
            list_err_PWF = np.append(list_err_PWF, err)
            theta_coinc = np.append(theta_coinc, theta)
            phi_coinc = np.append(phi_coinc, phi)
            k = np.array([-np.sin(theta)*np.cos(phi), -np.sin(theta)*np.sin(phi), -np.cos(theta)]) # reconstructing the arrival vector in the direct basis (+N,+W,+Z)
        except :
            theta = np.pi
            phi = 0
            print("theta, phi = ", theta*180/np.pi, phi*180/np.pi)
            k = np.array([100,100,100])
            theta_coinc = np.append(theta_coinc, theta)
            phi_coinc = np.append(phi_coinc, phi)
            list_err_PWF = np.append(list_err_PWF, 1)
        
# ----------------------------- chi2 measure for delay plot with PWF -----------------------------------------------------------

        event_coord_shower_axis = np.zeros(len(t_ants))
        for j in range(len(t_ants)) :
            event_coord_shower_axis[j] = np.dot(x_ants[j,:], 
                                            [- np.sin(theta) * np.cos(phi),
                                             - np.sin(theta) * np.sin(phi), 
                                             - np.cos(theta)]) # rajouté moins
            # print(event_coord_shower_axis[i])
        time_delay_rec =  event_coord_shower_axis / (c_light * 1.003) * 1e9 # in nanoseconds

        time_delay_exp_ns = t_ants * 1e9
        time_delay_exp_ns = time_delay_exp_ns - np.min(time_delay_exp_ns)
        argmin = np.argmin(time_delay_exp_ns)
        mask_sort_time_delay = np.argsort(time_delay_exp_ns)
        time_offset = time_delay_rec[argmin]

        chi2 = np.sum((time_delay_exp_ns[mask_sort_time_delay] - (time_delay_rec[mask_sort_time_delay] - time_offset))**2) / (sigma_time_antennas)**2 /len(t_ants)
        print("chi2 PWF : ", chi2)

        chi2_run = np.append(chi2_run, chi2)
        
        DU_id_i = DU_id[np.int32(rec_coinc[:,1]) == i] # create a list with the info of a specific coincidence event

# ----------------------------- chi2 measure for delay plot with SWF ------------------------

        distance_ant_source = np.zeros(len(t_ants))
        coord_source_event = np.array([SWF_x[i],
                                    SWF_y[i],
                                    np.abs(SWF_z[i])])
        for j in range(len(t_ants)) :
            distance_ant_source[j] = np.sqrt(np.sum((coord_source_event - x_ants[j,:])**2, axis=0))
        time_delay_rec_SWF = distance_ant_source / (c_light * 1.003) * 1e9 # in nanoseconds

        time_delay_exp_ns = t_ants * 1e9
        time_delay_exp_ns = time_delay_exp_ns - np.min(time_delay_exp_ns)
        argmin = np.argmin(time_delay_exp_ns)
        mask_sort_time_delay = np.argsort(time_delay_exp_ns)
        time_offset_SWF = time_delay_rec_SWF[argmin]

        chi2_O_SWF = np.sum((time_delay_exp_ns[mask_sort_time_delay] - (time_delay_rec_SWF[mask_sort_time_delay] - time_offset_SWF))**2) / (sigma_time_antennas)**2 /len(t_ants)
        print("chi2 SWF : ", chi2_O_SWF)

        chi2_SWF_run = np.append(chi2_SWF_run, chi2_O_SWF)

# ----------------------------- Getting the traces and measuring e_V . e_B and k . e_V ------------------------

        # with CD data, all information on an event is contained in a single entry
        # entry_nb = np.int32(DU_id[np.sum(counts[:i]),4])
        file_CD.tadc.get_entry(entry_nb[0])
        print(file_CD.tadc.du_id)
        for j in range(np.int32(counts[i])) : # loop over all the triggered antennas
            # For CD data, we get the same entry, but with UD, it needs to change
            file_CD.trawvoltage.get_entry(entry_nb[j])
            file_CD.tadc.get_entry(entry_nb[j])

            # Measuring e_V . e_B method
            print(j+1, counts[i])
            print(file_CD.tadc.du_id[int(DU_id_i[j, -1])])
            # print(file_CD.tadc.trace_ch[int(DU_id_i[j])][1])
            list_traces[0] = file_CD.trawvoltage.trace_ch[int(DU_id_i[j,-1])][1]
            list_traces[1] = file_CD.trawvoltage.trace_ch[int(DU_id_i[j,-1])][2]
            list_traces[2] = file_CD.trawvoltage.trace_ch[int(DU_id_i[j,-1])][3]

            voltage_norm = np.sqrt((list_traces[0])**2 + (list_traces[1])**2 + (list_traces[2])**2)

            volt_pulse = np.argwhere(voltage_norm > 3*np.mean(voltage_norm[500:]))
            voltpulse = np.full(1024, False)
            if len(volt_pulse) != 0 :
                voltpulse[np.int32(volt_pulse[0][0]):np.int32(volt_pulse[-1][0])] = True
            
            list_eV_eB = np.append(list_eV_eB, polar_scalar_product(list_traces, 
                                                                    B_geo,
                                                                    voltpulse))
            list_k_eV = np.append(list_k_eV, polar_scalar_product(list_traces,
                                                                  k*np.array([1,-1,1]),
                                                                  voltpulse)) # we write k in the right basis (+N,+E,+Z)


            t = np.linspace(0, 2048e-9, 1024) # pulse measured on 2 048 ns (steps of 2 ns)

            if np.sum(voltpulse) != 0 :
                time_pulse = t[voltpulse][-1] - t[voltpulse][0]
            else :
                time_pulse = 0
            
            time_pulse_event = np.append(time_pulse_event, time_pulse * 1e9) # in nanoseconds

    # Clustering cut part (we need the lists phi_coinc and theta_coinc to be complete)

    
    with open(f'{fpath}/Recons_param_table.txt', 'w') as f :
        # f.write("# LineNumber EventID PWF_phi PWF_theta PWF_error e_V.e_B k.e_B time_pulse\n")
        for i in range(len(rec_coinc[:,0])) :
            id_coinc = np.int32(rec_coinc[i,1]) # coincidence event identification number
            f.write(f"{i} {id_coinc} {phi_coinc[id_coinc]} {theta_coinc[id_coinc]} {list_err_PWF[id_coinc]} {chi2_run[id_coinc]} {chi2_SWF_run[id_coinc]} {list_eV_eB[i]} {list_k_eV[i]} {time_pulse_event[i]}\n") # LineNumber, EventID, PWF phi, PWF theta, PWF error, chi2, chi2_SWF, e_V.e_B, k.e_B, time of pulse in ns

    # print('len(rec[:,0]) = ', len(rec_coinc[:,0]))
    # print('len(rec[:,1]) = ', len(np.unique(rec_coinc[:,1])))
    # print('len(eV_eB) = ', len(list_eV_eB))
    # print('len(phi) = ', len(phi_coinc))
    # print('len(err_PWF) = ', len(list_err_PWF))


if __name__ == "__main__":
    param_write(sys.argv[1])