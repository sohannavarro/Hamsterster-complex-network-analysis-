import numpy as np
import matplotlib.pyplot as plt

plt.style.use('./mplstyle/science.mplstyle')
plt.rcParams.update({
    "text.usetex": False,
    "font.family": "STIXGeneral"
})

def theoretical_clustering(degrees):
    degrees = np.array(degrees)
    return 1/(degrees-1)

labels = ['']
things = ['degree_distribution', 'cum_degree_distribution', 'knn', 'clustering']
colors = ['purple', 'green', 'red', 'blue']
ylabels = ['$P(k)$', '$P_{cum}(k)$', r'$\bar{k}_{nn}$', r'$\bar{c}(k)$']
xlabel = 'Degree'
title_things = ['Degree distribution', 'Complementary cumulative degree distribution', 'Average nearest neighbors degree', 'Clustering']
title_labels = ['']


for j, l in enumerate(labels):
    for i, thing in enumerate(things):
        plt.figure(figsize=(4.5, 2.65))
        filename = '../results/{}{}.dat'.format(thing, l)
        output_file = './plot_{}{}.pdf'.format(thing, l)

        data = np.loadtxt(filename)
        x = data[:,0]
        y = data[:,1]
        plt.yscale('log')
        plt.xscale('log')

        if thing == 'knn':
            plt.ylim(0.08, 1.5)
        
        if thing == 'clustering':
            degrees = np.arange(min(x), max(x))
            plt.plot(degrees, theoretical_clustering(degrees), ':k', label=r'$\frac{1}{(k-1)}$')
            plt.yscale('linear')
            plt.ylim(-0.1, 0.5)
        
        plt.plot(x, y, '.', c = 'c', markeredgecolor = None, markeredgewidth = 0.5)
        plt.xlabel(xlabel)
        plt.ylabel(ylabels[i])
        plt.title(title_things[i] + title_labels[j])
        plt.savefig(output_file, format = 'pdf')
       
