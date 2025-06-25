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

labels = ['', '_configuration_model', '_configuration_model_100']
things = ['knn', 'clustering']
# colors = ['purple', 'green', 'red', 'blue']
ylabels = [r'$k_{nn}$', r'$\bar{c}(k)$']
xlabel = 'Degree'
title_things = ['Average nearest neighbors degree', 'Clustering']
title_labels = ['', ' (1 CM)', '']
legend_labels = ['Real network', '1 CM', '100 CM']
styles = ['.k', '.m', '.c']
k = 0
for i, thing in enumerate(things):
    plt.figure(figsize=(4.5, 2.65))
    for j, l in enumerate(labels):
        filename = '../results/{}{}.dat'.format(thing, l)
        output_file = './plot_{}_comparison.pdf'.format(thing)

        data = np.loadtxt(filename)
        x = data[:,0]
        y = data[:,1]
        
        plt.yscale('log')
        plt.xscale('log')
        
        if thing == 'knn':
            plt.ylim(0.08, 1.5)
        
        if thing == 'clustering':
            if k < 1:
                k += 1
                degrees = np.arange(min(x), max(x))
                plt.plot(degrees, theoretical_clustering(degrees), ':k', label=r'$\frac{1}{(k-1)}$')
            plt.yscale('linear')
            plt.ylim(-0.1, 0.5)
        
        plt.plot(x, y, styles[j], label = legend_labels[j])
            
    plt.xlabel(xlabel)
    plt.ylabel(ylabels[i])
    plt.title(title_things[i] + ' (Comparison)')
    plt.legend(frameon=True)
    plt.savefig(output_file, format = 'pdf')      
