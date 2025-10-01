# GP300_Event_Selection

This repository contains all codes necessary to launch a selection of GP300 events to try and find cosmic rays in the data. One can use it to create plots about selected events such as delay plots, footprints showing trigger times, traces, and direction arrival.

## Requirements

You will need the GRANDlib software environment.
This code uses Arsene FERRIERE's PWF algorithm (available publicly on github: https://github.com/arsenefer/PWF_reconstruction/tree/main) as well as PTREND's SWF algorithm (available here: https://github.com/MarionGuelfand/Reconstruction).

## How to use

The heart of the repository is contained in the `analysis_init` directory.

### `file_makers`

The following codes are built so that they can be used in a chain.
All `.py` codes create text files where they extract the inormation needed for the next step. Those files are usefull when one wants to draw distributions for triggered events.

- `Extract_CD.py` and `Extract_UD.py`: codes extracting information about events in one root file, respectively for CD and UD files. By default, only take into account events with at least 5 antennas. They create three text files, in which each line corresponds to a triggered antenna, and which constructions are as follows:
    - `Rec_coinctable.txt`: Line Number -- Coincidence Number -- Trigger time wrt ref_time (see below) -- Peak in voltage trace
    - `Coord_antennas.txt`: Line Number -- X coordinate -- Y coordinate -- Z coordinate; the coordinates are measured with GRAND modules, with origin set at DAQ (find long lat in `basics/imported_fcts.py`)
    - `DU_id.txt`: Channel triggered -- Id of DU triggered -- ref_time_seconds -- ref_time_nanoseconds -- Index of the event in root file -- Index of signal in the event entry; ref_time_seconds and ref_time_nanoseconds correspond to the time of first event (with 0 being set on 01/01/1970)
    argument: path of the root file to examine
    what to change: change the output path to a directory you want all files stored in. By default, it will create a tree of directories such that you end up with {written_files} = {your_directory}/{year_root_file}/{month_root_file}/{root_info_files}/
- `Param_cut.py`: creates a file containing parameters used for selection cuts. First needs to run PTREND's SWF.
    - `Recons_param_table.txt`: Line Number -- Coincidence Number -- Direction arrival $\phi$ -- Direction arrival $\theta$ -- Error on PWF calculation -- $\chi^2$ for PWF delay plots -- $\chi^2$ for SWF delay plots -- Polarization eV.eB -- Polarization eV.k -- Duration of Pulse (in ns)
    argument: written_files, path of the files created in the previous step
- `Cut_apply.py`: applies the cuts with parameters set in `basics\cut_parameters.py`. Builds two files:
    - `Cuts_passed.txt`: Coincidence Number -- Zenith cut Indicator -- Cluster cut Indicator -- Polarization cut Indicator -- $\chi^2$ cut Indicator; the indicators tell if an event passed a cut (1) or not (0)
    - `List_events_passing_all_cuts.txt`: Name of root file -- index of event in root file -- Coincidence Number -- Number of Antennas triggered -- Direction arrival $\phi$ -- Direction arrival $\theta$ -- Shower core position $X$ -- Shower core position $Y$ -- Shower core position $Z$ -- Median Polarization of Traces -- $\chi^2$ for SWF delay plots; 
    argument: written_files
- `Event_plots.py`: creates plots for events that passed the cuts. Creates a new directory where you can find the figures. Plots built include:
    - {event}_arrival.png: polar plot displaying the direction arrival of the event using PWF
    - {event}_delay_plot.png: plot comparing the measured time of triggered antennas with the expected one using the shower core position given by PTREND's SWF
    - {event}_footprint.png: plot showing triggered antennas in the layout, including time delay of trigger and maximum of trace
    - {event}_polar.png: plotting the distribution of polarization for each antenna in the event
    - {event}_trace_freq.png: plot showing the trace of the triggered channel for each antenna, as well a its Fourier transform
    - {event}_trace_zoom.png: plot showing all channels of each antenna triggered, zoomed in between 0.2 and 1 μs (where the signal is situated) 

### `treatment_launchers`

Those programs are built to automaticaly apply the different steps to a file, or a list of files.
- `Full_file_treatment`: treatement from `Extract_*.py` to `Event_plots.py`; for `.py`, applies to one file; for`.sh`, applies to a list of files
- `Param_and_cut_treatment`: treatment from `Param_cut.py` to `Event_plots.py`; for `.py`, applies to one file; for`.sh`, applies to a list of files

### What to change

You will have to change some outputs paths in the files. It includes:
- `Extract_UD.py`, line 13
- `Extract_CD.py`, line 20
- `Event_plots.py`, line 12