%% Export the reference-workspace b-value audit.
% This script reports the numerical b-values stored in representative Y-axis
% reference workspaces and their relative loss. Figure labels follow the
% manuscript display convention; this script does not rerun fmincon.

script_directory = fileparts(mfilename('fullpath'));
repository_root = fileparts(fileparts(script_directory));
addpath(genpath(fullfile(repository_root, 'src')));
output_directory = fullfile(repository_root, 'results', 'analyses', 'bvalue_loss');
if ~exist(output_directory, 'dir'), mkdir(output_directory); end

targets = {'acoustic', 'vibration'};
frequencies_hz = [90 120 150];
number_of_rows = numel(targets) * numel(frequencies_hz);
optimization_target = strings(number_of_rows, 1);
frequency_column_hz = zeros(number_of_rows, 1);
axis_column = strings(number_of_rows, 1);
b_original_column = zeros(number_of_rows, 1);
b_optimized_column = zeros(number_of_rows, 1);
loss_column_percent = zeros(number_of_rows, 1);
source_workspace = strings(number_of_rows, 1);
row_index = 0;
for target_index = 1:numel(targets)
    target = targets{target_index};
    for frequency_hz = frequencies_hz
        row_index = row_index + 1;
        workspace_file = case_workspace_path(target, 'extreme', frequency_hz, 'y', 'precomputed');
        case_result = load_case_workspace(workspace_file);
        b_original = case_result.metrics.b_original_s_per_mm2;
        b_optimized = case_result.metrics.b_optimized_s_per_mm2;
        loss_percent = 100 * (1 - b_optimized / b_original);
        optimization_target(row_index) = string(target);
        frequency_column_hz(row_index) = frequency_hz;
        axis_column(row_index) = "Y";
        b_original_column(row_index) = b_original;
        b_optimized_column(row_index) = b_optimized;
        loss_column_percent(row_index) = loss_percent;
        source_workspace(row_index) = string(workspace_file);
    end
end
rows = table(optimization_target, frequency_column_hz, axis_column, b_original_column, b_optimized_column, loss_column_percent, source_workspace, ...
    'VariableNames', {'optimization_target','frequency_hz','axis','raw_b_original_s_per_mm2','raw_b_optimized_s_per_mm2','b_value_loss_percent','source_workspace'});

writetable(rows, fullfile(output_directory, 'raw_workspace_bvalue_audit.csv'));
write_markdown(rows, fullfile(output_directory, 'raw_workspace_bvalue_audit.md'));
disp(rows(:, 1:6));
fprintf('Saved raw b-value audit outputs to:\n  %s\n', output_directory);

function write_markdown(rows, file_path)
file_id = fopen(file_path, 'w');
assert(file_id >= 0, 'Cannot write %s.', file_path);
cleanup = onCleanup(@() fclose(file_id));
fprintf(file_id, '# Reference-workspace b-value audit\n\n');
fprintf(file_id, 'All values are read directly from the representative Y-axis reference workspaces. Figure labels use the manuscript display convention.\n\n');
fprintf(file_id, '| Target | Frequency (Hz) | Axis | Raw original b | Raw optimized b | Loss (%%) |\n');
fprintf(file_id, '|---|---:|---|---:|---:|---:|\n');
for index = 1:height(rows)
    fprintf(file_id, '| %s | %d | %s | %.3f | %.3f | %.3f |\n', ...
        rows.optimization_target(index), rows.frequency_hz(index), rows.axis(index), ...
        rows.raw_b_original_s_per_mm2(index), rows.raw_b_optimized_s_per_mm2(index), rows.b_value_loss_percent(index));
end
end
