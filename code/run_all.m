% RUN_ALL  Every simulation and every figure of the paper (MATLAB or GNU Octave, no toolbox needed).
% Results go to ../res, figures to ../figures. To draw the figures from saved results only:  plot_figures
% Rough times on two cores: 1: 5 min, 2: 3 min, 3: 60 min, 4: 10 min, 5: 25 min, 6: 60 min, 7: 100 min, 8: 5 min, 9: 15 min, 10: 30 min.
if ~exist(fullfile('..','res'),'dir'), mkdir(fullfile('..','res')); end
run_1_spectra; clear
run_2_axis; clear
run_3_particles; clear
run_4_trains; clear
run_5_fdtd; clear
run_6_controls; clear
run_7_agglomeration; clear
run_8_snapshots; clear
run_9_fractal; clear
run_10_open_pipe; clear
plot_figures
