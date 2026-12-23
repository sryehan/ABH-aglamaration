% RUN_ALL  Every simulation of the paper (MATLAB or GNU Octave, no toolbox needed).
% Results go to ../res; then draw the figures with  python figures/make_figures.py
% Rough times on two cores: 1: 5 min, 2: 3 min, 3: 60 min, 4: 10 min, 5: 25 min, 6: 60 min.
if ~exist(fullfile('..','res'),'dir'), mkdir(fullfile('..','res')); end
run_1_spectra; clear
run_2_axis; clear
run_3_particles; clear
run_4_trains; clear
run_5_fdtd; clear
run_6_controls
