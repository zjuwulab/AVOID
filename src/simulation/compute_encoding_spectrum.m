function spectrum = compute_encoding_spectrum(original, optimized, inversion, dt)
%COMPUTE_ENCODING_SPECTRUM Calculate the optimization-style encoding spectrum.
% The returned Pearson r follows the historical constraint convention:
% one-sided FFT amplitudes interpolated to the approximately 1 Hz grid.
% Use compute_display_encoding_power for the separate publication figure.

arguments
    original (:,1) double
    optimized (:,1) double
    inversion (:,1) double
    dt (1,1) double {mustBePositive}
end
if numel(original) ~= numel(optimized) || numel(original) ~= numel(inversion)
    error('AVOID:EncodingSpectrum', 'Waveforms and inversion signs must have equal lengths.');
end
originalM0 = cumsum(original .* inversion) * dt;
optimizedM0 = cumsum(optimized .* inversion) * dt;
[frequency, originalAmplitude] = one_sided_spectrum(originalM0, dt);
[~, optimizedAmplitude] = one_sided_spectrum(optimizedM0, dt);
spectrum = struct('frequency_hz', frequency, 'original_amplitude', originalAmplitude, ...
    'optimized_amplitude', optimizedAmplitude, 'original_power', originalAmplitude .^ 2, ...
    'optimized_power', optimizedAmplitude .^ 2, 'pearson_r', corr(originalAmplitude, optimizedAmplitude));
end

function [frequency, amplitude] = one_sided_spectrum(data, dt)
n = numel(data);
nfft = 2 ^ nextpow2(n);
frequency_spacing_hz = 1 / (dt * nfft);
raw = fft(data, nfft);
native_amplitude = abs(raw(1:nfft / 2 + 1) * 2 / n);
amplitude = 1000 * abs(interp(native_amplitude, round(frequency_spacing_hz / 1)));
frequency = (0:numel(amplitude)-1).';
end
