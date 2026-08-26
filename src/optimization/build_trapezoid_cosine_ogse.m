function [gradient, info] = build_trapezoid_cosine_ogse(config)
%BUILD_TRAPEZOID_COSINE_OGSE Construct the original trapezoidal-cosine OGSE seed.
%   This preserves the waveform construction and upper-bound search used in
%   the 20250724 acoustic and vibration optimization scripts.

arguments
    config (1,1) struct
end

n = config.initialSampleCount;
lobeCount = config.initialLobeCount;
bValue = -1;
halfPeriodSamples = round((1 / (2 * config.frequencyHz)) / config.timeStepSeconds);

while config.targetB_sPerMm2 >= ceil(bValue)
    [candidate, bValue, details] = construct_waveform(n, lobeCount, config);
    n = n + 4 * halfPeriodSamples;
    lobeCount = lobeCount + 2;
end

gradient = candidate;
info = details;
info.lobeCount = lobeCount - 2;
info.bValue_sPerMm2 = bValue;
info.sampleCount = n - 4 * halfPeriodSamples;
end

function [gradient, bValue, info] = construct_waveform(n, lobeCount, config)
dt = config.timeStepSeconds;
gamma = config.gyromagneticRatio_kHzPerT;
gradient = zeros(n, 1);
adcSamples = ceil(config.echoSpacingMs * 1e-3 / dt);
refocusSamples = ceil(config.refocusingDurationMs * 1e-3 / dt);
inversionIndex = floor(n + adcSamples);
inversionIndex = floor(inversionIndex / 2);
inversion = ones(n, 1);
inversion(inversionIndex:end) = -1;
centerIndex = inversionIndex + ceil(refocusSamples / 2);
afterRefocusCount = n - centerIndex;

rampSamples = floor(config.gradientMax_Tpm / config.slewMax_Tpmpers / dt);
if rampSamples < 1
    error('The specified gradient and slew limits do not permit a sampled ramp.');
end
halfPeriodSamples = round((1 / (2 * config.frequencyHz)) / dt);
plateauFull = halfPeriodSamples - 2 * rampSamples;
plateauHalf = plateauFull / 2 - rampSamples / 2;
if plateauFull < 0 || plateauHalf < 0
    error('Frequency and hardware limits result in a negative OGSE plateau.');
end

rampUp = (1:rampSamples) * config.slewMax_Tpmpers * dt;
rampDown = (rampSamples:-1:1) * config.slewMax_Tpmpers * dt;
halfLobe = [rampUp, repmat(config.gradientMax_Tpm, 1, ceil(plateauHalf)), rampDown].';
fullLobe = [rampUp, repmat(config.gradientMax_Tpm, 1, ceil(plateauFull)), rampDown].';
fullLobeSamples = numel(fullLobe);
halfLobeSamples = numel(halfLobe);

lastIndex = centerIndex + halfLobeSamples;
gradient(centerIndex + 1:lastIndex) = halfLobe;
for count = 0:lobeCount - 1
    first = centerIndex + halfLobeSamples + count * fullLobeSamples + 1;
    last = first + fullLobeSamples - 1;
    if last > n
        error('The OGSE seed does not fit in the selected diffusion encoding duration.');
    end
    if mod(count, 2) == 0
        gradient(first:last) = -fullLobe;
    else
        gradient(first:last) = fullLobe;
    end
end
first = centerIndex + halfLobeSamples + lobeCount * fullLobeSamples + 1;
last = first + halfLobeSamples - 1;
if last > n
    error('The OGSE seed does not fit in the selected diffusion encoding duration.');
end
gradient(first:last) = halfLobe;

mirrorStart = centerIndex - afterRefocusCount - refocusSamples;
mirrorStop = centerIndex - refocusSamples;
gradient(mirrorStart:mirrorStop) = gradient(centerIndex:end);

q = cumsum(gradient .* inversion) * dt;
bValue = (gamma * 2 * pi)^2 * sum(q .^ 2) * dt;
info = struct('inversion', inversion, 'inversionIndex', inversionIndex, ...
    'centerIndex', centerIndex, 'afterRefocusCount', afterRefocusCount, ...
    'rampSamples', rampSamples, 'fullPlateauSamples', plateauFull, ...
    'halfPlateauSamples', plateauHalf, 'halfPeriodSamples', halfPeriodSamples, ...
    'refocusingSamples', refocusSamples);
end
