function output_directory = plot_case_results(target, protocol, frequency_hz, data_source)
%PLOT_CASE_RESULTS Plot all three axes from released or recomputed case data.
% Precomputed is the default reproducibility mode. Recomputed expects a folder.

if nargin < 4, data_source = 'precomputed'; end
repository_root = initialize_avoid(false);
target = lower(target); protocol = lower(protocol);
output_directory = prepare_output_directory(target, protocol, frequency_hz);
axis_labels = {'x', 'y', 'z'};
for axis_index = 1:numel(axis_labels)
    axis_label = axis_labels{axis_index};
    if strcmpi(data_source, 'precomputed')
        workspace_file = case_workspace_path(target, protocol, frequency_hz, axis_label, 'precomputed');
    else
        workspace_file = fullfile(data_source, sprintf('%s_%s_%dhz_%s_recomputed.mat', ...
            target, protocol, frequency_hz, axis_label));
    end
    case_result = load_case_workspace(workspace_file);
    figure_handle = make_case_figure(case_result, target, protocol, frequency_hz, axis_label, repository_root);
    base_name = sprintf('%s_%s_%dhz_%s_panel', target, protocol, frequency_hz, axis_label);
    save_figure_outputs(figure_handle, output_directory, base_name);
    drawnow;
    if frequency_hz == 90 && strcmp(axis_label, 'y')
        make_effective_waveform_figure(case_result, target, protocol, frequency_hz, output_directory);
    end
end
fprintf('Plotted %s %s %d Hz from %s. Results: %s\n', target, protocol, frequency_hz, data_source, output_directory);
end

function figure_handle = make_case_figure(case_result, target, protocol, frequency_hz, axis_label, repository_root)
original = case_result.original_waveform(:); optimized = case_result.optimized_waveform(:);
dt = case_result.dt_s; time_ms = (0:numel(original)-1)' .* dt .* 1e3;
figure_handle = figure('Color', 'w', 'Position', [50 50 1000 800], ...
    'Name', sprintf('AVOID %s %s %d Hz %s-axis', target, protocol, frequency_hz, axis_label));
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; hold on; grid on; box on;
plot(time_ms, original .* 1e3, '-', 'Color', [0.85 0.325 0.098], 'LineWidth', 2.4);
plot(time_ms, optimized .* 1e3, '-', 'Color', [0 0.447 0.741], 'LineWidth', 2.4);
raw_b_original = case_result.metrics.b_original_s_per_mm2;
raw_b_optimized = case_result.metrics.b_optimized_s_per_mm2;
title(sprintf('%s %s %d Hz %s-axis waveform, single-axis b: %.1f -> %.1f s/mm^2', ...
    capitalize(target), protocol, frequency_hz, upper(axis_label), raw_b_original, raw_b_optimized), ...
    'FontSize', 16, 'FontWeight', 'bold');
xlabel('Time (ms)', 'FontSize', 16, 'FontWeight', 'bold');
ylabel('G (mT/m)', 'FontSize', 16, 'FontWeight', 'bold');
y_limit_gradient = 1.1 * max(abs([original; optimized])) * 1e3;
xlim([10 50]); ylim([-y_limit_gradient y_limit_gradient]);
set(gca, 'FontSize', 14, 'FontWeight', 'bold', 'LineWidth', 1.1);

nexttile; hold on; grid on; box on;
if strcmp(target, 'acoustic')
    frf = load_acoustic_frf(fullfile(repository_root, 'data', 'frf', 'acoustic', 'frf_acoustic_20_5000hz.mat'));
    original_response = predict_acoustic_response(original, dt, frf, axis_label);
    optimized_response = predict_acoustic_response(optimized, dt, frf, axis_label);
    plot(original_response.frequency_hz, original_response.amplitude, 'Color', [0.85 0.325 0.098], 'LineWidth', 1.9);
    plot(optimized_response.frequency_hz, optimized_response.amplitude, 'Color', [0 0.447 0.741], 'LineWidth', 1.9);
    response_peak = max([original_response.amplitude; optimized_response.amplitude]);
    xlabel('Frequency (Hz)', 'FontSize', 16, 'FontWeight', 'bold');
    ylabel('A-weighted pressure (Pa)', 'FontSize', 16, 'FontWeight', 'bold');
    xlim([20 5000]); ylim([0 1.1 * response_peak]);
    title(sprintf('SPL(A): %.2f -> %.2f dBA', original_response.spl_a_db, optimized_response.spl_a_db), ...
        'FontSize', 16, 'FontWeight', 'bold');
else
    frf = load_vibration_frf(fullfile(repository_root, 'data', 'frf', 'vibration_head'));
    original_response = predict_vibration_response(original, dt, frf, axis_label);
    optimized_response = predict_vibration_response(optimized, dt, frf, axis_label);
    plot(original_response.frequency_hz, original_response.combined_amplitude, 'Color', [0.85 0.325 0.098], 'LineWidth', 1.9);
    plot(optimized_response.frequency_hz, optimized_response.combined_amplitude, 'Color', [0 0.447 0.741], 'LineWidth', 1.9);
    response_peak = max([original_response.combined_amplitude; optimized_response.combined_amplitude]);
    xlabel('Frequency (Hz)', 'FontSize', 16, 'FontWeight', 'bold');
    ylabel('Response amplitude', 'FontSize', 16, 'FontWeight', 'bold');
    xlim([0 500]); ylim([0 1.1 * response_peak]);
    title(sprintf('Normalized vibration level: %.2f -> %.2f', original_response.objective_value, optimized_response.objective_value), ...
        'FontSize', 16, 'FontWeight', 'bold');
end
set(gca, 'FontSize', 14, 'FontWeight', 'bold', 'LineWidth', 1.1);

nexttile; hold on; grid on; box on;
% Match the final publication scripts: standardized two-train display,
% 5 ms RF gap, two-sided eightfold-padded FFT, and shared normalization.
encoding = compute_display_encoding_power(original, optimized, case_result.inversion_sign, dt);
plot(encoding.frequency_hz, encoding.original_power, 'Color', [0.85 0.325 0.098], 'LineWidth', 2.4);
plot(encoding.frequency_hz, encoding.optimized_power, 'Color', [0 0.447 0.741], 'LineWidth', 2.4);
xlim([-200 200]); ylim([0 1.1]);
xlabel('Frequency (Hz)', 'FontSize', 16, 'FontWeight', 'bold');
ylabel('\bf|F(\omega)|^2 (a.u.)', 'Interpreter', 'tex', 'FontSize', 17);
set(gca, 'YTick', [], 'YTickLabel', [], 'FontSize', 14, 'FontWeight', 'bold', 'LineWidth', 1.1);
manuscript_r = compute_manuscript_encoding_correlation(original, optimized, case_result.inversion_sign, dt);
text(0.04, 0.90, sprintf('Pearson''s r = %.4f', manuscript_r), 'Units', 'normalized', ...
    'Color', [0.6350 0.0780 0.1840], 'FontWeight', 'bold', 'FontSize', 12);
end

function make_effective_waveform_figure(case_result, target, protocol, frequency_hz, output_directory)
[original, info_original] = rebuild_effective_ogse(case_result.original_waveform, case_result.inversion_sign, case_result.dt_s, 12.5);
[optimized, info_optimized] = rebuild_effective_ogse(case_result.optimized_waveform, case_result.inversion_sign, case_result.dt_s, 12.5);
moments_original = compute_moments_and_bvalue(original, info_original.inversion_sign, case_result.dt_s);
moments_optimized = compute_moments_and_bvalue(optimized, info_optimized.inversion_sign, case_result.dt_s);
time_ms = (0:numel(original)-1)' .* case_result.dt_s .* 1e3;
figure_handle = figure('Color', 'w', 'Position', [80 80 1080 720], ...
    'Name', sprintf('AVOID %s %s %d Hz Y-axis effective waveform and moments', target, protocol, frequency_hz));
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
[workspace_original_b, workspace_optimized_b] = effective_workspace_b(case_result);
plot_waveform_column(nexttile, time_ms, moments_original.effective_gradient, info_original, ...
    [0.85 0.325 0.098], sprintf('Non-optimized complete OG waveform, b = %.1f', workspace_original_b));
plot_waveform_column(nexttile, time_ms, moments_optimized.effective_gradient, info_optimized, ...
    [0 0.447 0.741], sprintf('Optimized complete OG waveform, b = %.1f', workspace_optimized_b));
plot_moment_column(nexttile, time_ms, moments_original, info_original, true);
plot_moment_column(nexttile, time_ms, moments_optimized, info_optimized, false);
save_figure_outputs(figure_handle, output_directory, sprintf('%s_%s_%dhz_y_effective_waveform_moments', target, protocol, frequency_hz));
drawnow;
end

function plot_waveform_column(axis_handle, time_ms, effective_gradient, info, color, title_text)
hold(axis_handle, 'on'); grid(axis_handle, 'on'); box(axis_handle, 'on');
plot(axis_handle, time_ms, effective_gradient .* 1e3, 'Color', color, 'LineWidth', 1.8);
y_limit = 1.12 * max(abs(effective_gradient)) * 1e3;
rf_center_ms = rf_center_time_ms(info, time_ms);
xline(axis_handle, rf_center_ms, '--', '180 RF', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.0, ...
    'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
xlim(axis_handle, [time_ms(1) time_ms(end)]); ylim(axis_handle, [-y_limit y_limit]);
xlabel(axis_handle, 'Time (ms)', 'FontSize', 13, 'FontWeight', 'bold');
ylabel(axis_handle, 'G_{eff} (mT/m)', 'FontSize', 13, 'FontWeight', 'bold');
title(axis_handle, title_text, 'FontSize', 14, 'FontWeight', 'bold');
set(axis_handle, 'FontSize', 12, 'FontWeight', 'bold', 'LineWidth', 1.0);
end

function plot_moment_column(axis_handle, time_ms, moments, info, show_legend)
hold(axis_handle, 'on'); grid(axis_handle, 'on'); box(axis_handle, 'on');
normalized_m0 = normalize_for_display(moments.m0);
normalized_m1 = normalize_for_display(moments.m1);
plot(axis_handle, time_ms, normalized_m0, 'Color', [0 0.447 0.741], 'LineWidth', 1.8);
plot(axis_handle, time_ms, normalized_m1, 'Color', [0.85 0.325 0.098], 'LineWidth', 1.8);
yline(axis_handle, 0, '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.8, 'HandleVisibility', 'off');
xline(axis_handle, rf_center_time_ms(info, time_ms), '--', '180 RF', 'Color', [0.35 0.35 0.35], ...
    'LineWidth', 1.0, 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
xlim(axis_handle, [time_ms(1) time_ms(end)]); ylim(axis_handle, [-1.05 1.05]);
xlabel(axis_handle, 'Time (ms)', 'FontSize', 13, 'FontWeight', 'bold');
ylabel(axis_handle, 'Moment (a.u.)', 'FontSize', 13, 'FontWeight', 'bold');
title(axis_handle, 'Cumulative moments', 'FontSize', 14, 'FontWeight', 'bold');
if show_legend
    legend_handle = legend(axis_handle, {'M_0','M_1'}, 'Location', 'none', 'Box', 'off', 'FontSize', 11);
    % The refocusing interval leaves the central portion of this panel clear.
    % Place the legend there, as in the manuscript effective-waveform figure.
    axis_position = axis_handle.Position;
    legend_handle.Units = 'normalized';
    legend_handle.Position = [axis_position(1) + 0.39 * axis_position(3), ...
        axis_position(2) + 0.42 * axis_position(4), 0.28 * axis_position(3), 0.22 * axis_position(4)];
end
set(axis_handle, 'FontSize', 12, 'FontWeight', 'bold', 'LineWidth', 1.0);
end

function values = normalize_for_display(values)
scale = max(abs(values));
if scale > 0 && isfinite(scale), values = values ./ scale; end
end

function time_ms = rf_center_time_ms(info, time_vector_ms)
pre_block_samples = diff(info.pre_block_native_indices) + 1;
rf_center_sample = 1 + pre_block_samples + floor(info.rf_gap_samples / 2);
time_ms = time_vector_ms(min(rf_center_sample, numel(time_vector_ms)));
end

function [original_b, optimized_b] = effective_workspace_b(case_result)
original_b = case_result.metrics.b_original_s_per_mm2;
optimized_b = case_result.metrics.b_optimized_s_per_mm2;
end

function output = capitalize(input), output = [upper(input(1)) input(2:end)]; end
