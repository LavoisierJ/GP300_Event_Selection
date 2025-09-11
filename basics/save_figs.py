import numpy as np
import matplotlib.pyplot as plt

from grand import ECEF, Geodetic, GRANDCS, LTP

from basics.imported_fcts import pass_matrix_eventsyst, point_isin_cone, coord_DAQ, c_light

dict_channel = {0:'X', 1:'Y'}

def direction_arrival(save_path,
                      event_index,
                      date,
                      PWF_coord
                      ) :
    """
    Entries :
        save_path : path to save the figure
        date : date of the event in the format YYYYMMDD_HHMMSS
        PWF_coord : zenith and azimuth angle of the event in radiants
        event_index : index of the event in the file
    Output :
        figure of the direction of arrival of the event
    """

    fig = plt.figure(figsize=(7,5))
    ax = fig.add_subplot(projection='polar')
    ax.set_ylim(0,90)
    ax.set_theta_zero_location("N")

    fig.suptitle(f"Event {event_index} on {date}",
                fontsize=19,
                wrap=True
                )

    ax.scatter(PWF_coord[1], 
            PWF_coord[0]*180/np.pi,
            label='outliers',
            s=100,
            marker="*"
            )
    plt.savefig(save_path + f"/{event_index}_arrival.png",
                format='png')
    plt.close()


def polar_distrib(save_path,
                  event_index,
                  date,
                  distrib_polar
                  ) :
    """
    Entries :
        save_path : path to save the figure
        event_index : index of the event in the file
        distrib_polar : array of scalar products between V and B_geo for each antenna
    Output :
        figure of the distribution of the scalar products
    """

    plt.hist(distrib_polar, bins=20)

    plt.title(f"Event {event_index} on {date}",
                fontsize=19,
                wrap=True
                )
    plt.suptitle(f"Mean : {np.mean(np.abs(distrib_polar)):.3f}, median : {np.median(np.abs(distrib_polar)):.3f}")
            
    plt.xlabel(r"$\vec{e}_V \cdot \vec{e}_B$",
            fontsize=19)
    plt.xticks(fontsize = 17)
    plt.ylabel("Counts",
            fontsize=19)
    plt.yticks(fontsize = 17)

    plt.tight_layout()

    plt.savefig(save_path + f"/{event_index}_polar.png",
                format='png')
    plt.close()

def trace_freq(save_path,
               event_index,
               date,
               list_traces,
               list_du_id,
               list_channel
               ) :
    """
    Entries :
        save_path : path to save the figure
        event_index : index of the event in the root file
        date : date of the event in the format YYYYMMDD_HHMMSS
        list_traces : list of traces for each antenna that detected the event
        list_du_id : list of DU ids for each antenna that detected the event
        list_channel : list of channels for each antenna that detected the event
    Output :
        figure of the triggered traces and their frequency spectrum
    """

    t = np.linspace(0, 2048e-9, 1024) # pulse measured on 2 048 ns (2 ns steps)
    nb_ant = len(list_du_id)
    fig, ax = plt.subplots(nb_ant, 2,
                            figsize=(14, nb_ant*2),
                            )

    fig.suptitle(f"Run {date}", y=1)

    xmin = 0.06e8

    for j in range(nb_ant) :
        Fourier = np.fft.fft(list_traces[j][np.int32(list_channel[j])]/1000)
        freq = np.fft.fftfreq(t.shape[-1], d=2048e-9/1024)
        Fourier_plot = np.abs(Fourier)
        
        ax[j,0].plot(t*10**6, 
                    list_traces[j][np.int32(list_channel[j])]/1000, 
                    label=f"{list_du_id[j]:.0f}, {dict_channel[list_channel[j]]}")
        ax[j,1].plot(freq, 
                    Fourier_plot)
        
        ax[j,0].sharex(ax[0,0])
        ax[j,0].set_ylabel("Voltage (mV)")
        ax[j,0].legend(loc=1)
        ax[j,0].tick_params(axis="x",direction="in")
        ax[j,0].tick_params(axis="y",direction="in") 

        ax[j,1].sharex(ax[0,1])
        ax[j,1].set_xlim(xmin=xmin)
        ax[j,1].set_ylim(ymax=1.1*np.max(Fourier_plot[freq>xmin]))
        ax[j,1].set_ylabel("FFT Amplitude")
        ax[j,1].tick_params(axis="x",direction="in")
        ax[j,1].tick_params(axis="y",direction="in") 

    ax[-1,0].set_xlabel(r"Time [$\mu$s]")
    ax[-1,1].set_xlabel(r"Frequencies [Hz]")
    fig.tight_layout()

    plt.savefig(save_path + f"/{event_index}_trace_freq.png",
                format='png')

    plt.close()

def trace_zoom(save_path,
               event_index,
               date,
               list_traces,
               list_du_id
               ) :
    """
    Entries :
        save_path : path to save the figure
        event_index : index of the event in the root file
        date : date of the event in the format YYYYMMDD_HHMMSS
        list_traces : list of traces for each antenna that detected the event
        list_du_id : list of DU ids for each antenna that detected the event
        date : date of the event in the format YYYYMMDD_HHMMSS
    Output :
        figure of the triggered traces with a zoom on the pulse
    """

    t = np.linspace(0, 2048e-9, 1024) # pulse measured on 2 048 ns (2 ns steps)
    nb_ant = len(list_du_id)
    fig, ax = plt.subplots(nb_ant, 1,
                                figsize=(11, nb_ant*2),
                                )

    fig.suptitle(f"Run {date}", y=1)


    for j in range(nb_ant) :
        
        ax[j].plot(t*10**6, 
                    list_traces[j][0]/1000, 
                    label=f"Channel X")
        
        ax[j].plot(t*10**6, 
                    list_traces[j][1]/1000, 
                    label=f"Channel Y")
        
        ax[j].plot(t*10**6, 
                    list_traces[j][2]/1000, 
                    label=f"Channel Z")

        ax[j].set_xlim(0.2, 1)
        ax[j].sharex(ax[0])
        ax[j].title.set_text(f'DU {list_du_id[j]:.0f}')
        ax[j].set_ylabel("Voltage (mV)")
        ax[j].tick_params(axis="x",direction="in")
        ax[j].tick_params(axis="y",direction="in")
        ax[j].legend(loc=1)

    fig.tight_layout()

    plt.savefig(save_path + f"/{event_index}_trace_zoom.png",
                format='png')

    plt.close()

def footprint(save_path,
              event_index,
              date,
              list_antennas_xyz,
              time_trigger,
              max_traces,
              list_du_id,
              PWF_coord,
              SWF_coord,
              chi2_SWF_delay
              ) :
    """
    Entries :
        save_path : path to save the figure
        event_index : index of the event in the file
        date : date of the event in the format YYYYMMDD_HHMMSS
        list_antennas_xyz : array of all antennas in the array with their DU id and their coordinates
        time_trigger : list of time of trigger for each antenna that detected the event
        list_du_id : list of DU ids for each antenna that detected the event
        PWF_coord : array of the (theta, phi) coordinates of the plane wave fit
        SWF_coord : array of the (x, y, z) coordinates of the spherical wave fit
    Output :
        figure of the footprint of the event
    """

    list_DU = list_antennas_xyz[:,0]

    nb_ant = len(time_trigger)
    antenna_amp = np.zeros(len(list_DU))
    antenna_time_arrival = np.zeros(len(list_DU)) - 100


    for j in range(nb_ant) :
        # antenna_j = list_antennas[list_antennas[:,0]==np.int32(DU_id_i[j,1])]
        antenna_j = np.argwhere(np.int32(list_DU) == np.int32(list_du_id[j]))
        antenna_amp[antenna_j] = max_traces[j]/1000 # in mV
        antenna_time_arrival[antenna_j] = time_trigger[j]

    mask_trig_ant = (antenna_time_arrival >=0)
    min_arrival_time = np.min(antenna_time_arrival[mask_trig_ant])
    antenna_time_arrival_delay = antenna_time_arrival - min_arrival_time

    theta_arrival = PWF_coord[0]
    phi_arrival = PWF_coord[1]
    antenna_coord = list_antennas_xyz[:,1:]
    source_coord = np.array([SWF_coord[0],
                            SWF_coord[1],
                            np.abs(SWF_coord[2])])

    opening_angle = .9*np.pi/180


    x = np.linspace(np.min(antenna_coord[:,0]), np.max(antenna_coord[:,0]), 100)
    y = np.linspace(np.min(antenna_coord[:,1]), np.max(antenna_coord[:,1]), 100)
    X, Y = np.meshgrid(x, y)
    Z = np.zeros(np.shape(X)) + np.mean(antenna_coord[:,2])
    # for i in range(np.shape(X)[0]) :
    #     points = np.array([X[i], Y[i], Z[i]]).T
    #     points_EAS = pass_matrix_eventsyst(theta_arrival,
    #                                         phi_arrival,
    #                                         points,
    #                                         source_coord)
    #     mask_points_incone = point_isin_cone(opening_angle,
    #                                             points_EAS)

    #     if np.sum(mask_points_incone) > 0 :
    #         plt.scatter(-points[mask_points_incone][:,1],
    #                         points[mask_points_incone][:,0],
    #                         color='red',
    #                         s=10,
    #                         alpha=1
    #                         )

    # for i in range(np.shape(X)[0]) :
    #     points = np.array([X[i], Y[i], Z[i]]).T
    #     points_EAS = pass_matrix_eventsyst(theta_arrival,
    #                                         phi_arrival,
    #                                         points,
    #                                         source_coord)
    #     mask_points_incone = point_isin_cone(opening_angle+err_PWF_outlier,
    #                                             points_EAS)

    #     if np.sum(mask_points_incone) > 0 :
    #         plt.scatter(-points[mask_points_incone][:,1],
    #                         points[mask_points_incone][:,0],
    #                         color='orange',
    #                         s=10,
    #                         alpha=.5
    #                         )
    plt.figure(figsize=(8,6))

    for i in range(len(list_DU)) :
        plt.scatter(-list_antennas_xyz[i,2], 
                    list_antennas_xyz[i,1],
                    marker="+",
                    color='black')
        plt.text(- list_antennas_xyz[i,2], 
                list_antennas_xyz[i,1], 
                f"{list_DU[i]:.0f}", 
                ha='left')

    cm_time_delay = plt.cm.get_cmap('viridis')

    sc = plt.scatter(- list_antennas_xyz[mask_trig_ant][:,2], 
                    list_antennas_xyz[mask_trig_ant][:,1], 
                c=antenna_time_arrival_delay[mask_trig_ant]*1e6, # in microseconds
                cmap=cm_time_delay,
                s=antenna_amp[mask_trig_ant]*10
                # alpha=alpha_time_delay
    )

    cbar_amp = plt.colorbar()

    cbar_amp.set_label(r"Time delay ($\mu$s)", rotation=270, fontsize=17, labelpad=+20)

    plt.title(f"Event {event_index}, Run {date}",
            fontsize=19)


    # plt.xticks([1000, 2000, 3000, 4000], fontsize = 15)
    plt.xlabel("Easting (m)",
            fontsize=17)
    plt.yticks(fontsize = 15)
    plt.ylabel("Northing (m)",
            fontsize=17)
    plt.legend(title=f"chi2 SWF delay = {chi2_SWF_delay:.2e}\n Voltage (mV)",
            *sc.legend_elements("sizes", num=3, func=lambda s:s/10),
            loc="upper right"
            )
    plt.tick_params(axis="x",direction="in")
    plt.tick_params(axis="y",direction="in")

    plt.tight_layout()

    plt.savefig(save_path + f"/{event_index}_footprint.png",
                format='png')
    plt.close()


def delay_plots_SWF(save_path,
                    event_index,
                    date,
                    list_antennas_xyz,
                    list_du_id,
                    time_trigger,
                    SWF_coord,
                    chi2_SWF_delay
                    ) :
    """
    Entries :
        save_path : path to save the figure
        event_index : index of the event in the root file
        date : date of the event in the format YYYYMMDD_HHMMSS
        list_antennas_xyz : array of all antennas in the array with their DU id and their coordinates
        list_DU : list of DU ids for each antenna that detected the event
        antenna_time_arrival : list of time of trigger for each antenna that detected the event
        SWF_coord : array of the (x, y, z) coordinates of the spherical wave fit
        chi2_SWF_delay : chi2 of the SWF reconstruction used for the delay plot
    Output :
        figure of the delay plot of the event
    """

    list_DU = list_antennas_xyz[:,0]
    nb_ant = len(time_trigger)
    antenna_time_arrival = np.zeros(len(list_DU)) - 100
    plt.figure(figsize=(7,7))
    for j in range(nb_ant) :
        # antenna_j = list_antennas[list_antennas[:,0]==np.int32(DU_id_i[j,1])]
        antenna_j = np.argwhere(np.int32(list_DU) == np.int32(list_du_id[j]))
        antenna_time_arrival[antenna_j] = time_trigger[j]

    mask_trig_ant_ex = np.array((antenna_time_arrival >=0))

    distance_ant_source = np.zeros(len(antenna_time_arrival[mask_trig_ant_ex]))
    coord_source_event = np.array([SWF_coord[0],
                                SWF_coord[1],
                                SWF_coord[2]])
    for j in range(len(antenna_time_arrival[mask_trig_ant_ex])) :
        distance_ant_source[j] = np.sqrt(np.sum((coord_source_event - list_antennas_xyz[mask_trig_ant_ex][j,1:])**2, axis=0))
    time_delay_rec_SWF = distance_ant_source / (c_light * 1.003) * 1e9 # in nanoseconds

    time_delay_exp = antenna_time_arrival[mask_trig_ant_ex]
    time_delay_exp_ns = time_delay_exp * 1e9
    time_delay_exp_ns = time_delay_exp_ns - np.min(time_delay_exp_ns)
    argmin = np.argmin(time_delay_exp_ns)
    mask_sort_time_delay = np.argsort(time_delay_exp_ns)


    time_offset = time_delay_rec_SWF[argmin]


    plt.plot(np.linspace(time_delay_exp_ns[mask_sort_time_delay][0], time_delay_exp_ns[mask_sort_time_delay][-1], 100),
            np.linspace(time_delay_exp_ns[mask_sort_time_delay][0], time_delay_exp_ns[mask_sort_time_delay][-1], 100),
            color='red')

    # print(time_offset)

    plt.scatter(time_delay_exp_ns[mask_sort_time_delay], (time_delay_rec_SWF[mask_sort_time_delay] - time_offset), # enlevé moins
                color='black')

    for i in range(np.sum(mask_trig_ant_ex)) :
        plt.text(time_delay_exp_ns[i], (time_delay_rec_SWF[i] - time_offset), 
                f"{list_DU[mask_trig_ant_ex][i]:.0f}", 
                ha='left')

    plt.title(f"Event {event_index}, Run {date}",
                        fontsize=19)
    plt.suptitle(f"chi2 : O :{chi2_SWF_delay:.2E}")
    plt.xlabel("Measured time arrival (ns)",
            fontsize=17)
    plt.xticks(fontsize = 15)
    plt.ylabel("Expected time arrival (ns)",
            fontsize=17)
    plt.yticks(fontsize = 15)

    plt.tight_layout()

    plt.savefig(save_path + f"/{event_index}_delay_plot.png",
                format='png')
    plt.close()