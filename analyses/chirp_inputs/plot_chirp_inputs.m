%% Reproduce Supporting Figures S6 and S7 sweep excitation waveforms.
% Both panels read the sweep excitation waveform vectors exported from the
% scanner sequences used for the corresponding FRF measurements.

script_directory = fileparts(mfilename('fullpath'));
repository_root = fileparts(fileparts(script_directory));
acoustic_data_file = fullfile(repository_root, 'data', 'chirp', 'acoustic_sweep_chirp_5mtm.mat');
vibration_data_file = fullfile(repository_root, 'data', 'chirp', 'vibration_sweep_chirp_25mtm.mat');
output_directory = fullfile(repository_root, 'results', 'analyses', 'chirp_inputs');
if ~isfolder(output_directory)
    mkdir(output_directory);
end

acoustic = load_sweep_excitation(acoustic_data_file, 'Acoustic', 'scanner-sequence export', ...
    5, [20 5000], 4.86, [0 400], [0 5500], 0.65, 1.05);
plot_chirp(acoustic, output_directory);

vibration = load_sweep_excitation(vibration_data_file, 'Vibration', 'scanner-sequence export', ...
    25, [10 500], 490 / 512, [0 400], [0 550], 0.90, 1.20);
plot_chirp(vibration, output_directory);

function chirp = load_sweep_excitation(data_file, name, data_source, peak_mtm, target_band_hz, nominal_df_hz, ...
    time_window_ms, frequency_window_hz, waveform_line_width, spectrum_line_width)
assert(isfile(data_file), 'AVOID:MissingChirpData', ...
    'Missing scanner-sequence sweep excitation vector: %s', data_file);
loaded = load(data_file, 'gradient_mtm', 'sample_interval_s', 'source_metadata');
assert(isfield(loaded, 'gradient_mtm') && isfield(loaded, 'sample_interval_s'), ...
    'AVOID:InvalidChirpData', 'The sweep excitation data file has an invalid schema.');

chirp = struct();
chirp.name = name;
chirp.data_source = data_source;
chirp.waveform_mtm = loaded.gradient_mtm(:);
chirp.dt_s = loaded.sample_interval_s;
chirp.peak_mtm = peak_mtm;
chirp.target_band_hz = target_band_hz;
chirp.nominal_df_hz = nominal_df_hz;
chirp.time_window_ms = time_window_ms;
chirp.frequency_window_hz = frequency_window_hz;
chirp.waveform_line_width = waveform_line_width;
chirp.spectrum_line_width = spectrum_line_width;
if isfield(loaded, 'source_metadata')
    chirp.source_metadata = loaded.source_metadata;
end
end

function plot_chirp(chirp, output_directory)
time_s = (0:numel(chirp.waveform_mtm) - 1).' * chirp.dt_s;
[frequency_hz, amplitude_mtm] = single_sided_spectrum(chirp.waveform_mtm, chirp.dt_s);
in_window = frequency_hz >= chirp.frequency_window_hz(1) & frequency_hz <= chirp.frequency_window_hz(2);

figure_handle = figure('Color', 'w', 'Position', [100 100 900 650], ...
    'Name', sprintf('%s sweep waveform and spectrum', chirp.name));
subplot(2, 1, 1);
plot(time_s * 1000, chirp.waveform_mtm, 'Color', [0 0.45 0.74], 'LineWidth', chirp.waveform_line_width);
grid on; box on;
xlim(chirp.time_window_ms);
ylim(1.12 * chirp.peak_mtm * [-1 1]);
xlabel('Time (ms)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Gradient (mT/m)', 'FontSize', 14, 'FontWeight', 'bold');
title(sprintf('%s sweep excitation (%.0f mT/m)', chirp.name, chirp.peak_mtm), ...
    'FontSize', 16, 'FontWeight', 'bold');
set(gca, 'FontSize', 12, 'FontWeight', 'bold', 'LineWidth', 1.0);

subplot(2, 1, 2);
plot(frequency_hz, amplitude_mtm, 'Color', [0.85 0.33 0.10], 'LineWidth', chirp.spectrum_line_width);
grid on; box on;
xlim(chirp.frequency_window_hz);
ylim([0 1.14 * max(amplitude_mtm(in_window))]);
xlabel('Frequency (Hz)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Single-sided FFT amplitude (mT/m)', 'FontSize', 14, 'FontWeight', 'bold');
title(sprintf('Single-sided amplitude spectrum, target %.0f-%.0f Hz, design spacing %.4g Hz', ...
    chirp.target_band_hz(1), chirp.target_band_hz(2), chirp.nominal_df_hz), ...
    'FontSize', 16, 'FontWeight', 'bold');
set(gca, 'FontSize', 12, 'FontWeight', 'bold', 'LineWidth', 1.0);

file_stem = sprintf('%s_sweep_chirp', lower(chirp.name));
savefig(figure_handle, fullfile(output_directory, [file_stem '.fig']));
exportgraphics(figure_handle, fullfile(output_directory, [file_stem '.png']), 'Resolution', 300);
exportgraphics(figure_handle, fullfile(output_directory, [file_stem '.pdf']), 'ContentType', 'vector');
fprintf('%s chirp (%s): %d samples, %.3f ms, %.4g Hz FFT bin, peak %.3f mT/m\n', ...
    chirp.name, chirp.data_source, numel(chirp.waveform_mtm), numel(chirp.waveform_mtm) * chirp.dt_s * 1000, ...
    1 / (numel(chirp.waveform_mtm) * chirp.dt_s), max(abs(chirp.waveform_mtm)));
end

function [frequency_hz, amplitude_mtm] = single_sided_spectrum(waveform_mtm, dt_s)
number_of_samples = numel(waveform_mtm);
spectrum = abs(fft(waveform_mtm) / number_of_samples);
amplitude_mtm = spectrum(1:floor(number_of_samples / 2) + 1);
if numel(amplitude_mtm) > 2
    amplitude_mtm(2:end - 1) = 2 * amplitude_mtm(2:end - 1);
end
frequency_hz = (0:floor(number_of_samples / 2)).' / (number_of_samples * dt_s);
end
