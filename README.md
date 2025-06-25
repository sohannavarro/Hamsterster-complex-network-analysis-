# Structural and dynamical analysis of a real complex network 
## Compiling and running the simulation

This project includes a Makefile which should be used in order to compile its
source code. In order to install and compile this work one must run:
    
    $ git clone https://gitlab.com/sohannavarro/hamsterster-complex-network-analysis
    $ make

Compiling this project will produce a set of binary files corresponding to
different parts of the work. The order to run to generate the needed data
is the following:

- `network_analysis`: initial analysis of the Hamsterster network.
- `small_world`: generates clustering and ANND information for a SW network.
- `configuration_model`: generates a CM based on our initial network.
- `network_analysis_conf_model`: structural analysis of the CM.
- `configuration_model_100times`: generates 100 CM based on our initial network (saved in
`results/realizations`).
- `network_analysis_conf_model_100times`: analysis of the average results of 100 realizations of the CM.

All results are saved in the `results` folder.

The dynamics part of this work is run by:

- `dynamical_process`: performs a simulation of the SIS model in the Hamsterster network.

Dynamical results are saved in the folder `results_dynamics`.

To produce the plots for the structural analysis run:

    $ make `plots_first_part`

To produce the plots for the dynamical process run:

    $ make `plots_second_part`

To produce all plots (once all executables have been run):

    $ make `all_plots`

## Dependencies

All codes:
- [GNU Fortran (GFortran)](https://gcc.gnu.org/fortran/)
- make (optional)
- A POSIX compliant shell (such as [GNU Bash](https://www.gnu.org/software/bash/)) (optional)

Plotting scripts:
- [Python 3](https://www.python.org/)
  - [NumPy](https://numpy.org/)
  - [Matplotlib](https://matplotlib.org/)
  - [SciPy](https://scipy.org/)
- [cm-super TeX font package](https://ctan.org/pkg/cm-super)

## Credits

This project was developed by:

- Sohan Navarro (`<sohan81835@gmail.com>`)

The Matplotlib Python plotting scripts under the `plots` subfolder make
use of the `science.mplstyle` Matplotlib style, which is part of the
[SciencePlots project](https://github.com/garrettj403/SciencePlots) by [John
Garrett](https://github.com/garrettj403).
