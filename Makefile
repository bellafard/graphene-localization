# Build the graphene transfer-matrix simulation and reproduce the figures.
#
#   make            build the main program and the convergence demo into ./bin
#   make figures    run the sweeps and regenerate all figures/*.png
#   make clean      remove build artifacts and generated data

CXX      ?= g++
CXXFLAGS ?= -O2 -Wall
BIN       = bin

all: $(BIN)/honeycomb_tm $(BIN)/lyapunov_convergence

$(BIN)/honeycomb_tm: src/honeycomb_transfer_matrix.cc src/honeycomb.hpp | $(BIN)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN)/lyapunov_convergence: demo/lyapunov_convergence.cc src/honeycomb.hpp | $(BIN)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN):
	mkdir -p $(BIN)

figures: all
	cd demo && bash run_disorder_sweep.sh
	cd demo && ../$(BIN)/lyapunov_convergence 16 4000 10 1.0
	python3 analysis/plot_localization.py demo/localization_vs_disorder.dat figures/localization_length_vs_disorder.png
	python3 analysis/plot_convergence.py demo/lyapunov_convergence.dat figures/lyapunov_convergence.png
	python3 analysis/draw_ribbon.py && mv honeycomb_ribbon.png figures/

clean:
	rm -rf $(BIN) demo/*.dat

.PHONY: all figures clean
