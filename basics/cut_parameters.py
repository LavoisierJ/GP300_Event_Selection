import numpy as np

# Zenith
zenith_apply = True
theta_min = 60 * np.pi / 180 # minimal zenith angle in radiants
theta_max = 88 * np.pi / 180 # maximal zenith angle in radiants

# Cluster
cluster_apply = True
cluster_time_window = 5 # the time window taken for the clustering in seconds
cluster_space_window = 5 * np.pi / 180 # the angle window taken for the clustering in radiants

# Polarization
polarization_apply = True
pol_cut = 0.25 # maximal value of the scalar product between B_geo and the

# Delay plots SWF
chi2_SWF_apply = True
chi2_max_cut = 1e3 # maximal value of chi2 for the SWF reconstruction