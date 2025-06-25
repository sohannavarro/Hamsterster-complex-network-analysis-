FC = gfortran
FCFLAGS = -O3 -Wall -Wextra -fbacktrace -fcheck=all
PYTHON = python3
MODULES = subroutines.o
PROGRAMS = network_analysis small_world configuration_model configuration_model_100times network_analysis_conf_model network_analysis_conf_model_100times dynamical_process
PLOTSDIR = plot

all: $(PROGRAMS)

all_plots: plots_first_part plots_second_part

network_analysis: network_analysis.o $(MODULES)
	$(FC) $(FCFLAGS) -o $@ $^

network_analysis_conf_model_100times: network_analysis_conf_model_100times.o $(MODULES)
	$(FC) $(FCFLAGS) -o $@ $^

network_analysis_conf_model: network_analysis_conf_model.o $(MODULES)
	$(FC) $(FCFLAGS) -o $@ $^

small_world: small_world.o $(MODULES)
	$(FC) $(FCFLAGS) -o $@ $^

configuration_model: configuration_model.f90
	$(FC) $(FCFLAGS) -o $@ $^

configuration_model_100times: configuration_model_100times.f90
	$(FC) $(FCFLAGS) -o $@ $^

dynamical_process: dynamical_process.f90
	$(FC) $(FCFLAGS) -o $@ $^

subroutines.o: subroutines.f90
	$(FC) $(FCFLAGS) -c $< -o $@

%.o: %.f90 $(MODULES)
	$(FC) $(FCFLAGS) -c $< -o $@

plots_first_part:
	cd $(PLOTSDIR) && $(PYTHON) plotting.py && $(PYTHON) plotting_comparison.py

plots_second_part:
	cd $(PLOTSDIR) && $(PYTHON) plot_rho_evolution.py && $(PYTHON) plot_prevalence.py

clean:
	rm -f *.o *.mod $(PROGRAMS)
