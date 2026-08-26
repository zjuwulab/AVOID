function spectrum = compute_display_encoding_power(original, optimized, inversion, dt)
%COMPUTE_DISPLAY_ENCODING_POWER Recreate the published |F(omega)|^2 display.
% The display uses active pre/post OG trains separated by a fixed 5 ms RF
% gap, a two-sided eightfold zero-padded spectrum, and joint normalization.

arguments
    original (:,1) double
    optimized (:,1) double
    inversion (:,1) double
    dt (1,1) double {mustBePositive}
end
if numel(original) ~= numel(optimized) || numel(original) ~= numel(inversion)
    error('AVOID:DisplayEncodingPower', 'Waveforms and inversion signs must have equal lengths.');
end

[frequency_hz, original_power] = display_power_for_waveform(original, inversion, dt);
[optimized_frequency_hz, optimized_power] = display_power_for_waveform(optimized, inversion, dt);
if ~isequal(frequency_hz, optimized_frequency_hz)
    error('AVOID:DisplayEncodingPower', 'Display frequency axes are inconsistent.');
end

display_mask = frequency_hz >= -200 & frequency_hz <= 200;
common_peak = max([original_power(display_mask); optimized_power(display_mask)]);
if ~isfinite(common_peak) || common_peak <= 0
    common_peak = max([original_power; optimized_power]);
end
spectrum = struct('frequency_hz', frequency_hz, ...
    'original_power', original_power ./ common_peak, ...
    'optimized_power', optimized_power ./ common_peak, ...
    'display_mask', display_mask, ...
    'normalization_peak', common_peak);
end

function [frequency_hz, power] = display_power_for_waveform(waveform, inversion, dt)
threshold = max(abs(waveform)) * 1e-4;
if ~isfinite(threshold) || threshold <= 0
    threshold = eps;
end
pre_indices = find(abs(waveform) > threshold & inversion > 0);
post_indices = find(abs(waveform) > threshold & inversion < 0);
if isempty(pre_indices) || isempty(post_indices)
    error('AVOID:DisplayEncodingPower', 'Could not identify both active OG trains.');
end

pre_train = waveform(pre_indices(1):pre_indices(end));
post_train = waveform(post_indices(1):post_indices(end));
gap_samples = max(1, round(5e-3 / dt));
standardized_waveform = [pre_train; zeros(gap_samples, 1); post_train];
standardized_inversion = [ones(numel(pre_train), 1); -ones(gap_samples + numel(post_train), 1)];

gamma_rad_per_s_per_t = 42.577e6 * 2 * pi;
zeroth_moment = gamma_rad_per_s_per_t * dt * cumsum(standardized_waveform .* standardized_inversion);
nfft = 2 ^ nextpow2(numel(zeroth_moment)) * 8;
amplitude = abs(fftshift(fft(zeroth_moment, nfft) * dt));
sampling_frequency_hz = 1 / dt;
frequency_hz = ((0:nfft - 1).' * sampling_frequency_hz / nfft) - sampling_frequency_hz / 2;
power = amplitude .^ 2;
end
