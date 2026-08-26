function [waveform, info] = rebuild_effective_ogse(nativeWaveform, inversion, dt, rfGapMs)
%REBUILD_EFFECTIVE_OGSE Rebuild two active OG blocks with a fixed RF gap.

arguments
    nativeWaveform (:,1) double
    inversion (:,1) double
    dt (1,1) double {mustBePositive}
    rfGapMs (1,1) double {mustBeNonnegative} = 12.5
end
if numel(nativeWaveform) ~= numel(inversion)
    error('AVOID:RebuildOgse', 'nativeWaveform and inversion must have equal lengths.');
end
threshold = max(abs(nativeWaveform)) * 1e-4;
if threshold == 0
    error('AVOID:RebuildOgse', 'Cannot rebuild an all-zero waveform.');
end
flipIndex = find(diff(inversion) ~= 0, 1, 'first') + 1;
indices = (1:numel(nativeWaveform)).';
if isempty(flipIndex)
    preIndices = find(abs(nativeWaveform) > threshold & inversion > 0);
    postIndices = find(abs(nativeWaveform) > threshold & inversion < 0);
else
    preIndices = find(abs(nativeWaveform) > threshold & indices < flipIndex);
    postIndices = find(abs(nativeWaveform) > threshold & indices >= flipIndex);
end
if isempty(preIndices) || isempty(postIndices)
    error('AVOID:RebuildOgse', 'Could not identify both active OG blocks.');
end
preBlock = nativeWaveform(preIndices(1):preIndices(end));
postBlock = nativeWaveform(postIndices(1):postIndices(end));
gapSamples = max(2, round(rfGapMs * 1e-3 / dt));
preGapSamples = floor(gapSamples / 2);
postGapSamples = gapSamples - preGapSamples;
waveform = [0; preBlock; zeros(preGapSamples, 1); zeros(postGapSamples, 1); postBlock; 0];
info = struct('inversion_sign', [ones(1 + numel(preBlock) + preGapSamples, 1); ...
    -ones(postGapSamples + numel(postBlock) + 1, 1)], 'rf_gap_samples', gapSamples, ...
    'rf_gap_ms', gapSamples * dt * 1e3, 'pre_block_native_indices', [preIndices(1), preIndices(end)], ...
    'post_block_native_indices', [postIndices(1), postIndices(end)], 'duration_ms', numel(waveform) * dt * 1e3);
end
