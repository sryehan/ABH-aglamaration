% MATLAB_CHECK  Run this first: demo (about 2 min), then all 20 figures from the saved results.
% Everything printed goes to matlab_check_log.txt next to this file.
here = fileparts(mfilename('fullpath')); cd(here);
diary(fullfile(here,'matlab_check_log.txt')); disp(version);
demo_out = fullfile(here,'matlab_check.png'); tic; demo_quick; toc
plot_figures
disp('CHECK DONE'); diary off
