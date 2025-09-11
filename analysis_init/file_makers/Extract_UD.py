#!/pbs/home/x/xtian/.conda/envs/grandlib2304/bin/python3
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
from basics.imported_fcts import get_DU_coord, coord_DAQ


coord_origin = coord_DAQ


def safe_substraction(sec1, sec2):
    # Substract seconds in nanosecond
    # to avoid the rounding errors
    nanosec1 = np.round(sec1 * 1e9)
    nanosec2 = np.round(sec2 * 1e9)
    return (nanosec1 - nanosec2) / 1e9


# Offline T3 trigger
def grand_T3_trigger(arr_time_sorted, du_id, width, nDU):
    """
    Entrées :
        arr_time_sorted : liste
        du_id : liste d'entiers, id des antennes traitées
        width : demi temps de détection simultanée (car placé des deux cotés)
        nDU : nombre de DU nécessaire pour compter une coincidence
    Sorties :
        liste des instants où on a des coincidences
    """
    n = len(arr_time_sorted)
    arr_index = np.arange(n)
    triggr_time = np.array([], dtype=np.float64)
    i = 0
    t = arr_time_sorted[0] + width
    while t < arr_time_sorted[-1]:
        # crée un tableau de booléens en comparant la distance entre le temps 0 (arr_time_sorted[i]) et  +/- width
        mask_coin = np.abs(safe_substraction(arr_time_sorted, t)) <= width
        list_du_id_triggered = du_id[mask_coin]
        if len(list_du_id_triggered) != len(np.unique(list_du_id_triggered)):
            # DU is triggered more than once in one time window.
            # Skip this event.
            i += 1
            t = arr_time_sorted[i] + width
            continue
        # print(t)
        if np.sum(mask_coin) >= nDU:
            # Possible timing coincidence,
            # search around this time for the most DU triggered
            # Update the central timestamp to the trigger time of first DU + window
            triggr_time = np.append(triggr_time, t)
            # Jump to the next one, if goes to the end, exit
            # the 'window' here is half of the actual coincidence window (+/-) 
            mask_t_next = arr_time_sorted > (t + width)
            if np.sum(mask_t_next):
                i = arr_index[mask_t_next][0]
                # RAISON QU'IL TRIE : passer au-delà de la fenêtre de coincidence testée, pour démarrer directement sur une autre
                t = arr_time_sorted[i] + width
            else:
                # the end of the file, exit
                break
        else:
            i += 1
            t = arr_time_sorted[i] + width
          # renvoie les temps où on enregistre les coincidences ? On peut pas renvoyer les entrées ?
    return triggr_time


def extract_UD(fpath) :
    timewindow_ns = 5e3 # the coincidence timewindow, [ns]

    # fname = "data/GP13_UD/GP13_20240613_164741_RUN127_UD_RAW_ChanXYZ_20dB_11DUs_001.root"
    fname = fpath.split('/')[-1]
    date = fname.split('_')[1] + '_' + fname.split('_')[2]
    year = date[0:4]
    month = date[4:6]
    # RUN = fname.split('_')[3]
    # RUN_part = fname.split('-')[-1]

    out_path = "/sps/grand/jlavoisier/output/data_treatment/" + year + '/' + month + '/' + fname + '/'

    os.makedirs(out_path, exist_ok=True)
    file_GP13_UD = rt.DataFile(fpath)
    index_UD = []
    t = np.linspace(0, 2048e-9, 1024)

    # Liste qui va accueillir les indices des DU activés par un signal
    n = file_GP13_UD.tadc.get_number_of_entries()
    # nombre de DU comptés dans le fichier
    print("Nombre d'entrées : ", n)

    full_list_id = np.array([], dtype = np.int32)

    for i in range(n):
        file_GP13_UD.tadc.get_entry(i)
        full_list_id = np.append(full_list_id, file_GP13_UD.tadc.du_id)
        full_list_id = np.unique(full_list_id)
        if np.all(file_GP13_UD.tadc.trigger_pattern_10s) == False:
            # Les monitoring data sont activés toutes les 10 s, donc on les exclut ici
            index_UD.append(i)
            # On rajoute l'indice du DU s'il n'est pas marqué comme MD

    # print(len(index_UD))
    n_UD = len(index_UD)
    index_UD = np.array(index_UD)
    list_du_id = np.zeros(n_UD, dtype=int)
    list_du_n = np.zeros(n_UD, dtype=int)
    list_du_nanoseconds = np.zeros(n_UD, dtype=np.int64)
    list_du_seconds = np.zeros(n_UD, dtype=np.int64)
    list_traces = np.zeros((n_UD, 4, 1024), dtype=int)
    # 4 pour les 4 channels
    list_lat = np.zeros(n_UD, float)
    list_lon = np.zeros(n_UD, float)
    list_alt = np.zeros(n_UD, float)
    # position de chaque DU
    # plt.figure(figsize=(12, 4))
    _list_traces = np.zeros((4, 1024), dtype=int)
    for i, k in enumerate(index_UD):
        file_GP13_UD.tadc.get_entry(k)
        file_GP13_UD.trawvoltage.get_entry(k)
        # sortie des infos de chaque event : chaque appel au trawvoltage sera donc celui du DU k
        _list_du_n = len(file_GP13_UD.tadc.du_id)
        _list_du_id = file_GP13_UD.tadc.du_id[0]

        _list_lat = file_GP13_UD.trawvoltage.gps_lat[0]
        _list_lon = file_GP13_UD.trawvoltage.gps_long[0]
        _list_alt = file_GP13_UD.trawvoltage.gps_alt[0]

        Emodulus = np.sqrt(_list_traces[1]**2+_list_traces[2]**2+_list_traces[3]**2)
        hilbert_amp = np.abs(hilbert(Emodulus))
        peaktime = t[np.int32(np.argmax(hilbert_amp))]
        
        _list_du_nanoseconds = file_GP13_UD.tadc.du_nanoseconds[0] + peaktime
        _list_du_seconds = file_GP13_UD.tadc.du_seconds[0]
        # (pourquoi tout en 0 ?) -> tout est gardé dans des tableaux d'un élément
        _t_len = len(file_GP13_UD.tadc.trace_ch[0][1])
        if _t_len != 1024:
            # File is corrupted, exit
            os.rmdir(out_path)
            print(f"Trace length is not 1024 but {_t_len}.: " + fname)
            exit(1)
        _list_traces[0] = file_GP13_UD.tadc.trace_ch[0][0]
        _list_traces[1] = file_GP13_UD.tadc.trace_ch[0][1]
        _list_traces[2] = file_GP13_UD.tadc.trace_ch[0][2]
        _list_traces[3] = file_GP13_UD.tadc.trace_ch[0][3]
        
        list_du_id[i] = _list_du_id
        list_du_n[i] = _list_du_n
        list_du_nanoseconds[i] = _list_du_nanoseconds
        list_du_seconds[i] = _list_du_seconds
        list_traces[i] = _list_traces
        list_lat[i] = _list_lat
        list_lon[i] = _list_lon
        list_alt[i] = _list_alt

    # print("Liste des DU disponibles : ", full_list_id)
    # print("Liste des DU avec signaux : ", np.unique(list_du_id, return_counts=True))
    # print("Signaux reçus : ", len(list_du_id))
    # # print("Nombre de DU à prendre en compte pour une coincidence ?")
    # # nDU = int(input())
    nDU = 5
    
    # Sort the time
    ref_sec = np.min(list_du_seconds)
    ref_nanosec = list_du_nanoseconds[np.argmin(list_du_seconds)]
    
    # Get the time elapsed wrt the first time point
    list_sec0 = list_du_seconds - ref_sec
    list_nanosec0 = list_du_nanoseconds - ref_nanosec
    list_time0 = list_sec0.astype(np.float64) + list_nanosec0.astype(np.float64) / 1e9
    list_time0_sorted = np.sort(list_time0)
    mask_time0_sort = np.argsort(list_time0)
    list_du_id_sorted = list_du_id[mask_time0_sort]
    list_trigger_time = grand_T3_trigger(list_time0_sorted, list_du_id_sorted, timewindow_ns / 1e9, nDU)

    # print(list_trigger_time)
    # index_UD, Used to locate the entry in the original file
    n_UD = 0 # Linenumber
    i_event = 0 # Event ID
    # print(list_trigger_time)
    with open(f"{out_path}/Rec_coinctable.txt", 'w') as f:
        with open(f"{out_path}/Coord_antennas.txt", 'w') as f_coord:
            with open(f"{out_path}/DU_id.txt", 'w') as f_duid:
              for t in list_trigger_time:
                  # Coincidence timewindow
                  # on regarde dans la liste des instants où on trouve des coincidences quels instants sont vérifiés
                  # pourquoi utiliser la sorted ?
                  mask_time_coincidence = (np.abs(safe_substraction(list_time0_sorted, t)) <= (timewindow_ns / 1e9))
                  # print(t, np.sum(mask_time_coincidence))
                  for i, du_id in enumerate(list_du_id_sorted[mask_time_coincidence]):
                      # Use the GPS timestamp as trigger time for reconstruction
                      # The trigger channel can either be X or Y
                      channel_X = list_traces[mask_time0_sort][mask_time_coincidence,1,:][i]
                      channel_Y = list_traces[mask_time0_sort][mask_time_coincidence,2,:][i]
                      if np.max(channel_X) < np.max(channel_Y) :
                          channel = 'Y'
                          i_channel = 2
                      else :
                          channel = 'X'
                          i_channel = 1
                      index_peak = np.argmax(list_traces[mask_time0_sort][mask_time_coincidence,i_channel,:][i])
                      time_peak = index_peak * 2 # ns
                      # Use ChY as the peak amplitude
                      # prends le pic sur la position du max en channel 0 mais au channel Y
                      amp_peak = list_traces[mask_time0_sort][mask_time_coincidence,i_channel,:][i][index_peak]
                      # amp_peak = 1
                      # f.write(f"{n} {i_event} {second_with_nano[du_mask][mask_time_coincidence][i]:.9f} {amp_peak}\n") # LineNumber, EventID, TriggerTime, PeakAmplitude
                      # Use the first triggered DU as the time origin
                      f.write(f"{n_UD} {i_event} {list_time0_sorted[mask_time_coincidence][i]:.9f} {amp_peak}\n") # LineNumber, EventID, TriggerTime, PeakAmplitude
                      # Coordinates in meter
                      date = datetime.datetime.utcfromtimestamp(list_time0_sorted[mask_time_coincidence][i])
                      gcs = get_DU_coord(list_lat[mask_time0_sort][mask_time_coincidence][i],
                                        list_lon[mask_time0_sort][mask_time_coincidence][i],
                                        list_alt[mask_time0_sort][mask_time_coincidence][i],
                                        str(date)[:10])
                      f_coord.write(f"{n_UD} {gcs.x[0]} {gcs.y[0]} {gcs.z[0]}\n")
                      # écrit dans un fichier DU_id les id des DU qui sont dans la coincidence
                      f_duid.write(f"{channel} {list_du_id[mask_time0_sort][mask_time_coincidence][i]} {ref_sec} {ref_nanosec} {index_UD[mask_time0_sort][mask_time_coincidence][i]} {0}\n")
                      n_UD += 1
                  i_event += 1

    # print(i_event)

if __name__ == "__main__":
    extract_UD(sys.argv[1])