function response = predict_vibration_response(gradient, dt, frf, axisLabel, config)
%PREDICT_VIBRATION_RESPONSE Calculate the modeled head-coil vibration spectrum.
%   This follows Gradient_vibration_SPEC4_890 in the original scripts.

arguments
    gradient (:,1) double
    dt (1,1) double {mustBePositive}
    frf (1,1) struct
    axisLabel (1,:) char
    config (1,1) struct = default_config()
end

axisLabel = lower(axisLabel);
assert(ismember(axisLabel, {'x', 'y', 'z'}), 'axisLabel must be x, y, or z.');

samplesPerRepetition = round(config.vibrationRepetitionTimeSeconds / dt);
repeated = zeros(4 * samplesPerRepetition, 1);
for repetition = 1:4
    first = (repetition - 1) * samplesPerRepetition + 1;
    last = first + numel(gradient) - 1;
    if last > numel(repeated)
        error('AVOID:VibrationResponse', 'Gradient duration exceeds the modeled repetition time.');
    end
    repeated(first:last) = gradient;
end

n = numel(repeated);
df = 1 / (dt * n);
oneSided = abs(fft(repeated, n) * 2 / n);
oneSided = oneSided(1:n / 2 + 1);
first = ceil(config.vibrationFrequencyRangeHz(1) / df);
last = ceil(config.vibrationFrequencyRangeHz(2) / df);
gradientSpectrum = config.vibrationCalibrationScale * oneSided(first:last);

inputAxis = axisLabel;
outputAxes = {'u', 'v', 'w'};
directional = struct();
minLength = numel(gradientSpectrum);
for index = 1:numel(outputAxes)
    minLength = min(minLength, numel(frf.amplitude.(inputAxis).(outputAxes{index})));
end
gradientSpectrum = gradientSpectrum(1:minLength);
for index = 1:numel(outputAxes)
    outputAxis = outputAxes{index};
    directional.(outputAxis) = gradientSpectrum .* frf.amplitude.(inputAxis).(outputAxis)(1:minLength);
end
combined = sqrt(directional.u .^ 2 + directional.v .^ 2 + directional.w .^ 2);
frequency = linspace(config.vibrationFrequencyRangeHz(1), config.vibrationFrequencyRangeHz(2), minLength).';
weight = ones(minLength, 1);
weight(frequency <= config.lowFrequencyWeightCutoffHz) = config.lowFrequencyWeight;
weighted = sqrt((directional.u .* weight) .^ 2 + (directional.v .* weight) .^ 2 + (directional.w .* weight) .^ 2);
response = struct('frequency_hz', frequency, 'gradient_spectrum', gradientSpectrum, ...
    'directional', directional, 'combined_spectrum', combined, ...
    'combined_amplitude', combined, 'weighted_combined_spectrum', weighted, 'objective_value', sum(combined));
end

function config = default_config()
% Defaults retain Gradient_vibration_SPEC4_890 conventions when plotting
% a released workspace without an explicit optimization configuration.
config = struct('vibrationRepetitionTimeSeconds', 0.5, ...
    'vibrationFrequencyRangeHz', [10 500], 'vibrationCalibrationScale', 1000, ...
    'lowFrequencyWeightCutoffHz', 150, 'lowFrequencyWeight', 10);
end
