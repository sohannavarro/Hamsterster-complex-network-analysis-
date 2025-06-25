import numpy as np
import matplotlib.pyplot as plt

plt.style.use('./mplstyle/science.mplstyle')
plt.rcParams.update({
    "text.usetex": False,
    "font.family": "STIXGeneral"
})

l = [0.002069, 0.068793, 0.103845, 0.335982, 0.813918, 1.00000]
n = len(l)
# plt.rcParams["axes.prop_cycle"] = plt.cycler("color", plt.cm.viridis.colors)

colors = plt.cm.viridis_r(np.linspace(0, 1, n))

for i in range(n):
    l_str = '{:8.6f}'.format(l[i])
    file_name_sim = '../results_dynamics/simulation_l{}.out'.format(l_str)
    file_name_rk = '../results_dynamics/rk/runge_kutta_l{}.out'.format(l_str)

    data_sim = np.loadtxt(file_name_sim)
    time_sim = data_sim[:,0]
    prevalence_sim = data_sim[:,1]

    data_rk = np.loadtxt(file_name_rk)
    time_rk = data_rk[:,0]
    prevalence_rk = data_rk[:,1]

    plt.plot(time_rk, prevalence_rk, c = colors[i], linestyle = '--')
    plt.plot(time_sim, prevalence_sim, c = colors[i], label = r'$\lambda={:6.4f}$'.format(l[i]))
    plt.xlabel('t')
    plt.ylabel(r'$\rho$')
    plt.xlim(0, 10)
    plt.ylim(0, 1)
    plt.legend(loc='center left', bbox_to_anchor=(1, 0.5), fontsize=9)
    # plt.show()

plt.savefig('rho_evolution.pdf', format='pdf')

