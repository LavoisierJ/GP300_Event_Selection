"""
Code to extract information from CD root files

To be run in bash as :

python GP80_extract_CD.py path/to/root/file/file.root
"""
from grand.grandlib_classes.grandlib_classes import *
import grand.dataio.root_trees as rt
import numpy as np
import os
import sys
from scipy.signal import hilbert

# sys.path.append("/pbs/home/j/jlavoisier/grand")
# import glob
# from scipy.fft import rfftfreq, rfft, irfft
from grand import ECEF, Geodetic, GRANDCS, LTP
from GP13_UD_T3_offline import get_DU_coord, safe_substraction

coord_1078 = Geodetic(latitude=40.99368437530295, longitude=93.95411072589444, height=1205.9284000000027)
coord_DAQ = Geodetic(latitude=40.99434, longitude=93.94177, height=1262)

coord_origin = coord_DAQ

def extract_CD(fpath) :
    # fpath = '/sps/grand/data/gp13/GrandRoot/2024/11/GP13_20241102_154337_RUN127_MD_RAW_ChanXYZ_20dB_GP80_35DUs_10s_001.root'

    fname = fpath.split('/')[-1]
    date = fname.split('_')[1] + '_' + fname.split('_')[2]
    year = date[0:4]
    month = date[4:6]
    # RUN = fname.split('_')[3]
    # RUN_part = fname.split('-')[-1]

    out_path = "/sps/grand/jlavoisier/output/data_treatment/" + year + '/' + month + '/' + fname + '/'

    file_GP65_CD = rt.DataFile(fpath)

    n_event = file_GP65_CD.tadc.get_number_of_entries()
    print("Nombre de coincidences : ", n_event)
    nb_ant_per_event = np.zeros(n_event, dtype=int)
    nb_ant_really = np.zeros(n_event, dtype=int)

    # Parameters for CD
    timewindow_ns = 5e3 # the coincidence timewindow, [ns]
    nb_min_DU = 5 # the minimum number of DUs in a coincidence

    for i in range(n_event) :
        file_GP65_CD.tadc.get_entry(i)
        nb_ant_per_event[i] = np.int32(len(np.unique(file_GP65_CD.tadc.du_id)))

    mask_over_minDU = (nb_ant_per_event >= nb_min_DU)
    print(nb_ant_per_event[mask_over_minDU], len(nb_ant_per_event[mask_over_minDU]))

    if len(nb_ant_per_event[mask_over_minDU]) == 0 :
        print("No coincidence with more than", nb_min_DU, "DUs.")
        sys.exit()

    os.makedirs(out_path, exist_ok=True)

    n_CD = np.sum(nb_ant_per_event[mask_over_minDU])

    list_du_id = np.zeros(n_CD, dtype=int)
    list_du_n = np.zeros(n_CD, dtype=int)
    list_du_nanoseconds = np.zeros(n_CD, dtype=np.int64)
    list_du_seconds = np.zeros(n_CD, dtype=np.int64)
    list_traces = np.zeros((n_CD, 3, 1024), dtype=np.int64)
    # 4 pour les 4 channels
    list_lat = np.zeros(n_CD, float)
    list_lon = np.zeros(n_CD, float)
    list_alt = np.zeros(n_CD, float)

    t = np.linspace(0, 2048, 1024)

    # list containing the memory of DUs in a coincidence
    memory_DUid = np.array([])

    # list containing the index in the root file (since we don't keep coincidences with only 3 DUs)
    root_index = np.array([])

    #list containing the index in the coincidence to look at
    root_inside_index = np.array([])

    _list_traces = np.zeros((3, 1024), dtype=int)

    index_CD = 0
    for i in range(n_event) :
        if not(mask_over_minDU[i]) :
            continue
        
        file_GP65_CD.tadc.get_entry(i)
        file_GP65_CD.trawvoltage.get_entry(i)
        print(i)
        print(file_GP65_CD.tadc.du_id)
        for j in range(nb_ant_per_event[i]) :
            if np.isin(file_GP65_CD.tadc.du_id[j], memory_DUid) or file_GP65_CD.tadc.du_seconds[j] == 0 :
                continue
            else :
                memory_DUid = np.append(memory_DUid, file_GP65_CD.tadc.du_id[j])
            root_index = np.append(root_index, i)
            root_inside_index = np.append(root_inside_index, j)
            list_du_id[index_CD + j] = file_GP65_CD.tadc.du_id[j]
            list_lat[index_CD + j] = file_GP65_CD.trawvoltage.gps_lat[j]
            list_lon[index_CD + j] = file_GP65_CD.trawvoltage.gps_long[j]
            list_alt[index_CD + j] = file_GP65_CD.trawvoltage.gps_alt[j]

            _list_traces[0] = file_GP65_CD.trawvoltage.trace_ch[j][1]
            _list_traces[1] = file_GP65_CD.trawvoltage.trace_ch[j][2]
            _list_traces[2] = file_GP65_CD.trawvoltage.trace_ch[j][3]

            Emodulus = np.sqrt(_list_traces[0]**2+_list_traces[1]**2+_list_traces[2]**2)
            hilbert_amp = np.abs(hilbert(Emodulus))
            peaktime = t[np.int32(np.argmax(hilbert_amp))]

            list_du_nanoseconds[index_CD + j] = file_GP65_CD.tadc.du_nanoseconds[j] + peaktime
            list_du_seconds[index_CD + j] = file_GP65_CD.tadc.du_seconds[j]

            list_traces[index_CD + j] = _list_traces

        index_CD += nb_ant_per_event[i]
        nb_ant_really[i] = len(memory_DUid)
        print(memory_DUid)
        
        memory_DUid = np.array([])

    mask_repet = (list_du_seconds != 0)

    list_du_id = list_du_id[mask_repet]
    list_du_seconds = list_du_seconds[mask_repet]
    list_du_nanoseconds = list_du_nanoseconds[mask_repet]
    list_lat = list_lat[mask_repet]
    list_lon = list_lon[mask_repet]
    list_alt = list_alt[mask_repet]
    list_traces = list_traces[mask_repet]

    ref_sec = np.min(list_du_seconds)
    ref_nanosec = list_du_nanoseconds[np.argmin(list_du_seconds)]

    list_sec0 = list_du_seconds - ref_sec
    list_nanosec0 = list_du_nanoseconds - ref_nanosec

    list_sec0 = list_du_seconds - ref_sec
    list_nanosec0 = list_du_nanoseconds - ref_nanosec
    list_time0 = list_sec0.astype(np.float64) + list_nanosec0.astype(np.float64) / 1e9
    


    n_UD = 0 # Linenumber
    i = 0

    print(nb_ant_really)
    print(np.sum(nb_ant_really>=5))
    print(np.sum(nb_ant_per_event>=5))
    
    with open(f"{out_path}/Rec_coinctable.txt", 'w') as f:
        with open(f"{out_path}/Coord_antennas.txt", 'w') as f_coord:
            with open(f"{out_path}/DU_id.txt", 'w') as f_duid:
                for l in range(len(nb_ant_really)) :
                    if nb_ant_really[l] < nb_min_DU :
                        continue
                    event_begin = np.sum(nb_ant_really[:l])

                    for j in range(nb_ant_really[l]) :
                        channel_X = list_traces[event_begin + j,1,:]
                        channel_Y = list_traces[event_begin + j,2,:]
                        if np.max(channel_X) < np.max(channel_Y) :
                            channel = 'Y'
                            j_channel = 2
                        else :
                            channel = 'X'
                            j_channel = 1
                        index_peak = np.argmax(list_traces[event_begin + j,j_channel,:])
                        time_peak = index_peak * 2 # ns
                        # Use ChY as the peak amplitude
                        # prends le pic sur la position du max en channel 0 mais au channel Y
                        amp_peak = list_traces[event_begin + j,j_channel,:][index_peak]
                        # amp_peak = 1
                        # f.write(f"{n} {i_event} {second_with_nano[du_mask][mask_time_coincidence][i]:.9f} {amp_peak}\n") # LineNumber, EventID, TriggerTime, PeakAmplitude
                        # Use the first triggered DU as the time origin
                        f.write(f"{n_UD} {i} {list_time0[event_begin + j]:.9f} {amp_peak}\n") # LineNumber, EventID, TriggerTime, PeakAmplitude
                        # Coordinates in meter
                        date = datetime.datetime.utcfromtimestamp(list_time0[event_begin + j])
                        gcs = get_DU_coord(list_lat[event_begin + j],
                                        list_lon[event_begin + j],
                                        list_alt[event_begin + j],
                                        str(date)[:10])
                        f_coord.write(f"{n_UD} {gcs.x[0]} {gcs.y[0]} {gcs.z[0]}\n")
                        # écrit dans un fichier DU_id les id des DU qui sont dans la coincidence
                        f_duid.write(f"{channel} {list_du_id[event_begin + j]} {ref_sec} {ref_nanosec} {np.int32(root_index[event_begin + j])} {np.int32(root_inside_index[event_begin + j])}\n") # triggered channel, DU id, first trig sec, first trig nsec, index in root, UD in index
                        n_UD += 1
                    i += 1

if __name__ == "__main__":
    extract_CD(sys.argv[1])