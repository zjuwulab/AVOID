%% Plot the analysis-ready acoustic and vibration transfer functions used by AVOID.
% This script reproduces the transfer-function curves used in Fig. 3 from
% the released FRF datasets.

script_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(fileparts(script_dir));
out_dir = fullfile(repo_dir, 'results', 'analyses', 'transfer_functions');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

acoustic_file = fullfile(repo_dir, 'data', 'frf', 'acoustic', ...
    'frf_acoustic_20_5000hz.mat');
assert(exist(acoustic_file, 'file') == 2, 'Missing acoustic FRF: %s', acoustic_file);
S = load(acoustic_file, 'Processed_FRF_Data');
assert(isfield(S, 'Processed_FRF_Data'), 'Processed_FRF_Data is missing from %s.', acoustic_file);

axis_labels = {'X', 'Y', 'Z'};
acoustic_fields = {'T1_X_Axis', 'T1_Y_Axis', 'T1_Z_Axis'};
colors = lines(3);

fig_acoustic = figure('Color', 'w', 'Position', [100 100 980 760], ...
    'Name', 'Acoustic transfer functions used for modeling');
for k = 1:3
    data = S.Processed_FRF_Data.(acoustic_fields{k});
    assert(isfield(data, 'Frequency_Hz') && isfield(data, 'Normalized_Amplitude'), ...
        'The %s FRF has an unexpected format.', acoustic_fields{k});
    f_hz = data.Frequency_Hz(:);
    amplitude = data.Normalized_Amplitude(:);
    subplot(3, 1, k); hold on;
    plot(f_hz, a_weighting_amplitude(f_hz), 'Color', [0.60 0.60 0.60], 'LineWidth', 2.0);
    plot(f_hz, amplitude, 'Color', [0 0 0], 'LineWidth', 1.2);
    grid on; box on; xlim([20 5000]); ylim([0 1.2]);
    ylabel('Normalized amplitude', 'FontSize', 13, 'FontWeight', 'bold');
    title(sprintf('%s-coil acoustic transfer function', axis_labels{k}), 'FontSize', 15, 'FontWeight', 'bold');
    set(gca, 'FontSize', 12, 'FontWeight', 'bold', 'LineWidth', 1.0);
    if k == 1
        legend({'A-weighting reference', 'Acoustic FRF'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 10);
    end
end
xlabel('Frequency (Hz)', 'FontSize', 13, 'FontWeight', 'bold');
save_outputs(fig_acoustic, out_dir, 'acoustic_transfer_functions');

input_axes = {'x', 'y', 'z'};
output_axes = {'x', 'y', 'z'};
fig_vibration = figure('Color', 'w', 'Position', [920 100 980 760], ...
    'Name', 'Processed vibration transfer functions');
for i = 1:3
    subplot(3, 1, i); hold on;
    for j = 1:3
        file = fullfile(repo_dir, 'data', 'frf', 'vibration_head', sprintf( ...
            'frf_vibration_head_%s_to_%s_10_500hz.mat', input_axes{i}, output_axes{j}));
        assert(exist(file, 'file') == 2, 'Missing vibration FRF: %s', file);
        raw = load(file);
        values = first_numeric_vector(raw, file);
        f_hz = linspace(10, 500, numel(values)).';
        plot(f_hz, values ./ max(abs(values)), 'LineWidth', 1.1, ...
            'DisplayName', sprintf('%s to %s', upper(input_axes{i}), upper(output_axes{j})));
    end
    grid on; box on; xlim([10 500]); ylim([0 1.1]);
    ylabel('Normalized amplitude', 'FontSize', 13, 'FontWeight', 'bold');
    title(sprintf('%s-coil vibration transfer functions', upper(input_axes{i})), 'FontSize', 15, 'FontWeight', 'bold');
    legend('Location', 'eastoutside', 'Box', 'off', 'FontSize', 11);
    set(gca, 'FontSize', 12, 'FontWeight', 'bold', 'LineWidth', 1.0);
end
xlabel('Frequency (Hz)', 'FontSize', 13, 'FontWeight', 'bold');
save_outputs(fig_vibration, out_dir, 'vibration_transfer_functions');

fprintf('Saved Fig. 3 transfer-function outputs to:\n  %s\n', out_dir);

function amplitude = a_weighting_amplitude(f_hz)
    c1 = 12194.217^2; c2 = 20.598997^2; c3 = 107.65265^2; c4 = 737.86223^2;
    f2 = f_hz.^2;
    amplitude = 1.2589 * c1 .* f2.^2 ./ ((f2 + c2) .* sqrt((f2 + c3) .* (f2 + c4)) .* (f2 + c1));
end

function values = first_numeric_vector(raw, source_file)
    names = fieldnames(raw);
    assert(numel(names) == 1, 'Expected one variable in %s.', source_file);
    values = raw.(names{1});
    assert(isnumeric(values) && isvector(values), 'Expected a numeric vector in %s.', source_file);
    values = values(:);
end

function save_outputs(fig, out_dir, stem)
    savefig(fig, fullfile(out_dir, [stem '.fig']));
    exportgraphics(fig, fullfile(out_dir, [stem '.png']), 'Resolution', 300);
    exportgraphics(fig, fullfile(out_dir, [stem '.pdf']), 'ContentType', 'vector');
end
