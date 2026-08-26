function response = predict_acoustic_response(gradient, dt, frf, axisLabel, calibrationScale)
%PREDICT_ACOUSTIC_RESPONSE Calculate the A-weighted spectrum and SPL(A).
%   The calculation preserves the original FFT, interpolation, calibration,
%   and 20--5000 Hz A-weighting convention.

arguments
    gradient (:,1) double
    dt (1,1) double {mustBePositive}
    frf (1,1) struct
    axisLabel (1,:) char
    calibrationScale (1,1) double {mustBePositive} = 219
end

axisLabel = lower(axisLabel);
assert(ismember(axisLabel, {'x', 'y', 'z'}), 'axisLabel must be x, y, or z.');

targetFrequency = (20:5000).';
frfAmplitude = interp1(frf.frequency_hz(:), frf.amplitude.(axisLabel)(:), targetFrequency, 'linear', 'extrap');
n = numel(gradient);
nfft = 2 ^ nextpow2(n);
fftData = fft(gradient, nfft);
oneSided = abs(fftData(1:nfft / 2 + 1) * 2 / n);
df = 1 / (dt * nfft);
gradientSpectrum = abs(interp(oneSided, round(df / 1)));
gradientSpectrum = calibrationScale * gradientSpectrum(1:numel(targetFrequency));
unweighted = gradientSpectrum .* abs(frfAmplitude);
weighted = unweighted .* a_weighting(targetFrequency);
pressureRms = sqrt(0.5 * sum(weighted .^ 2));
response = struct('frequency_hz', targetFrequency, 'gradient_spectrum', gradientSpectrum, ...
    'unweighted_pressure_spectrum_pa', unweighted, 'weighted_pressure_spectrum_pa', weighted, ...
    'amplitude', weighted, 'spl_a_db', 20 * log10(pressureRms / 20e-6));
end

function weighting = a_weighting(frequency)
c1 = 12194.217 ^ 2;
c2 = 20.598997 ^ 2;
c3 = 107.65265 ^ 2;
c4 = 737.86223 ^ 2;
f2 = frequency .^ 2;
weighting = 1.2589 * c1 * (f2 .^ 2) ./ ((f2 + c2) .* sqrt((f2 + c3) .* (f2 + c4)) .* (f2 + c1));
end
