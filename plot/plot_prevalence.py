import os
import re
import numpy as np
import matplotlib.pyplot as plt

plt.style.use('./mplstyle/science.mplstyle')
plt.rcParams.update({
    "text.usetex": False,
    "font.family": "STIXGeneral"
})

# Define folders
sim_folder = '../results_dynamics/'
rk_folder = '../results_dynamics/rk/'

# Get all simulation and RK filenames
sim_files = [f for f in os.listdir(sim_folder) if f.startswith('simulation_l')]
rk_files = [f for f in os.listdir(rk_folder) if f.startswith('runge_kutta_l')]

# Match files with lambda as float
lambda_pattern = r'l([0-9.]+)\.out'

# Create dictionary for file pairs
file_pairs = {}

for sim_file in sim_files:
    match = re.search(lambda_pattern, sim_file)
    if match:
        lam = float(match.group(1))
        rk_file = f'runge_kutta_l{match.group(1)}.out'
        if rk_file in rk_files:
            file_pairs[lam] = (os.path.join(sim_folder, sim_file),
                               os.path.join(rk_folder, rk_file))

# Sort by lambda
sorted_lambdas = sorted(file_pairs.keys())

# Prepare plotting
prop_cycle = plt.rcParams['axes.prop_cycle']
colors = prop_cycle.by_key()['color']

array_ss_rk = []
array_ss_sim = []
array_lambdas = []

for idx, lam in enumerate(sorted_lambdas):
    file_name_sim, file_name_rk = file_pairs[lam]

    data_sim = np.loadtxt(file_name_sim)
    time_sim = data_sim[:, 0]
    prevalence_sim = data_sim[:, 1]

    data_rk = np.loadtxt(file_name_rk)
    time_rk = data_rk[:, 0]
    prevalence_rk = data_rk[:, 1]

    # Compute steady states after t > 2
    ss_rk = np.mean(prevalence_rk[time_rk > 2])
    ss_sim = np.mean(prevalence_sim[time_sim > 2])

    array_ss_rk.append(ss_rk)
    array_ss_sim.append(ss_sim)
    array_lambdas.append(lam)

plt.show()
plt.clf()

# Scatter plot of steady states
plt.scatter(array_lambdas, array_ss_rk, c = 'm',s=10, label='Runge-Kutta integration')
plt.scatter(array_lambdas, array_ss_sim, c = 'c', s=10, label='Gillespie algorithm')
plt.xlabel(r'$\lambda$')
plt.ylabel(r'$\rho_{st}$')
plt.ylim(0, 1)
plt.legend()
plt.savefig('steady_state_plot.pdf', format = 'pdf')

plt.scatter(array_lambdas, array_ss_rk, c = 'm',s=10, label='Runge-Kutta integration')
plt.scatter(array_lambdas, array_ss_sim, c = 'c', s=10, label='Gillespie algorithm')
plt.xlabel(r'$\lambda$')
plt.ylabel(r'$\rho_{st}$')
plt.ylim(0, 1)
plt.xscale('log')
plt.legend()
plt.savefig('steady_state_plot_log.pdf', format = 'pdf')
