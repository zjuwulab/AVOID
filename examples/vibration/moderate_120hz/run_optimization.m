% Recompute the moderate 120 Hz vibration optimization for X, Y, and Z axes.
script_directory = fileparts(mfilename('fullpath'));
repository_root = fileparts(fileparts(fileparts(script_directory)));
addpath(genpath(fullfile(repository_root, 'src')));
initialize_avoid(true);
run_case_optimization('vibration', 'moderate', 120);
