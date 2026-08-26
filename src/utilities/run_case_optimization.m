function output_directory = run_case_optimization(target, protocol, frequency_hz)
%RUN_CASE_OPTIMIZATION Recompute all three axes for one published case.
% Results are isolated below results/ and keep the released reference workspaces intact.

repository_root = initialize_avoid(true);
target = lower(target);
protocol = lower(protocol);
output_directory = prepare_output_directory(target, protocol, frequency_hz);

if strcmp(target, 'acoustic')
    assert(strcmp(protocol, 'extreme'), 'Acoustic cases use the extreme protocol.');
    configuration = make_acoustic_case_config(frequency_hz);
    frf = load_acoustic_frf(fullfile(repository_root, 'data', 'frf', 'acoustic', ...
        'frf_acoustic_20_5000hz.mat'));
    optimizer = @optimize_acoustic_case;
else
    configuration = make_vibration_case_config(frequency_hz, protocol);
    frf = load_vibration_frf(fullfile(repository_root, 'data', 'frf', 'vibration_head'));
    optimizer = @optimize_vibration_case;
end

axis_labels = {'x', 'y', 'z'};
summary = table('Size', [3 7], ...
    'VariableTypes', {'string','double','double','double','double','double','double'}, ...
    'VariableNames', {'axis','exit_flag','iterations','objective','b_original','b_optimized','pearson_r'});
for axis_index = 1:numel(axis_labels)
    axis_label = axis_labels{axis_index};
    fprintf('\n=== Recomputing %s %s %d Hz, %s axis ===\n', target, protocol, frequency_hz, axis_label);
    case_result = optimizer(configuration, frf, axis_label);
    output_name = sprintf('%s_%s_%dhz_%s_recomputed.mat', target, protocol, frequency_hz, axis_label);
    save(fullfile(output_directory, output_name), 'case_result', '-v7.3');
    summary(axis_index, :) = {string(axis_label), get_field(case_result, 'exit_flag'), ...
        get_nested(case_result, 'optimizer_output', 'iterations'), get_field(case_result, 'objective_value'), ...
        get_nested(case_result, 'metrics', 'b_original_s_per_mm2'), ...
        get_nested(case_result, 'metrics', 'b_optimized_s_per_mm2'), ...
        get_nested(case_result, 'metrics', 'pearson_r')};
end
writetable(summary, fullfile(output_directory, sprintf('%s_%s_%dhz_recompute_summary.csv', ...
    target, protocol, frequency_hz)));
fprintf('\nCompleted %s %s %d Hz. Results: %s\n', target, protocol, frequency_hz, output_directory);
end

function value = get_field(source, field_name)
if isfield(source, field_name), value = source.(field_name); else, value = NaN; end
end

function value = get_nested(source, parent, field_name)
if isfield(source, parent) && isfield(source.(parent), field_name)
    value = source.(parent).(field_name);
else
    value = NaN;
end
end
