function correlation = compute_manuscript_encoding_correlation(original, optimized, inversion, dt)
%COMPUTE_MANUSCRIPT_ENCODING_CORRELATION Match the paper's displayed r.
% This is the Pearson correlation of |F(omega)|^2 using the historical
% Gradient_SPEC convention: a one-sided FFT followed by integer-factor
% interpolation to its approximately 1 Hz display grid.

arguments
    original (:,1) double
    optimized (:,1) double
    inversion (:,1) double
    dt (1,1) double {mustBePositive}
end
if numel(original) ~= numel(optimized) || numel(original) ~= numel(inversion)
    error('AVOID:ManuscriptEncodingCorrelation', 'Waveforms and inversion signs must have equal lengths.');
end
original_amplitude = historical_gradient_spectrum(cumsum(original .* inversion) * dt, dt);
optimized_amplitude = historical_gradient_spectrum(cumsum(optimized .* inversion) * dt, dt);
correlation = corr(original_amplitude .^ 2, optimized_amplitude .^ 2);
end

function amplitude = historical_gradient_spectrum(moment, dt)
sample_count = numel(moment);
nfft = 2 ^ nextpow2(sample_count);
frequency_spacing_hz = 1 / (dt * nfft);
raw = fft(moment, nfft);
one_sided = abs(raw(1:nfft / 2 + 1) * 2 / sample_count);
amplitude = 1000 * abs(interp(one_sided, round(frequency_spacing_hz / 1)));
end
