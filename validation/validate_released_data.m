function report = validate_released_data(repository_root)
%VALIDATE_RELEASED_DATA Check that all public reference workspaces are readable.
%   REPORT = VALIDATE_RELEASED_DATA() verifies the public case-result schema
%   and basic waveform consistency without running an optimization.

if nargin < 1 || strlength(string(repository_root)) == 0
    repository_root = fileparts(fileparts(mfilename('fullpath')));
end
addpath(genpath(fullfile(repository_root, 'src')));
initialize_avoid(false);

files = dir(fullfile(repository_root, 'data', 'precomputed', '**', '*_precomputed.mat'));
assert(numel(files) == 24, 'Expected 24 released reference workspaces, found %d.', numel(files));
rows = repmat(struct('case_id', "", 'status', "FAIL", 'sample_count', NaN, ...
    'time_step_s', NaN, 'b_original_s_per_mm2', NaN, 'b_optimized_s_per_mm2', NaN), numel(files), 1);

for index = 1:numel(files)
    file = fullfile(files(index).folder, files(index).name);
    result = load_case_workspace(file);
    assert(numel(result.original_waveform) == numel(result.optimized_waveform), ...
        'Waveform lengths differ in %s.', file);
    assert(numel(result.inversion_sign) == numel(result.original_waveform), ...
        'Inversion-sign length differs in %s.', file);
    assert(isfinite(result.dt_s) && result.dt_s > 0, 'Invalid time step in %s.', file);
    assert(isfinite(result.metrics.b_original_s_per_mm2) && isfinite(result.metrics.b_optimized_s_per_mm2), ...
        'Missing b-value in %s.', file);
    rows(index) = struct('case_id', string(erase(files(index).name, '_precomputed.mat')), ...
        'status', "PASS", 'sample_count', numel(result.original_waveform), ...
        'time_step_s', result.dt_s, 'b_original_s_per_mm2', result.metrics.b_original_s_per_mm2, ...
        'b_optimized_s_per_mm2', result.metrics.b_optimized_s_per_mm2);
end

report = struct2table(rows);
assert(all(report.status == "PASS"), 'Released-data validation failed.');
disp(report);
fprintf('Released-data validation passed for %d reference workspaces.\n', height(report));
end
