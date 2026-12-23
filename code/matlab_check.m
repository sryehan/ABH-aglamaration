% Runs the quick demo and writes a log and a picture next to this file.
here = fileparts(mfilename('fullpath')); cd(here);
diary(fullfile(here,'matlab_check_log.txt')); disp(version);
demo_out = fullfile(here,'matlab_check.png'); tic; demo_quick; toc
disp('CHECK DONE'); diary off
