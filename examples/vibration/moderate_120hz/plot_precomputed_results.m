% Reproduce the moderate 120 Hz vibration result panels from released workspaces.
script_directory = fileparts(mfilename('fullpath'));
repository_root = fileparts(fileparts(fileparts(script_directory)));
addpath(genpath(fullfile(repository_root, 'src')));
initialize_avoid(false);
plot_case_results('vibration', 'moderate', 120, 'precomputed');
