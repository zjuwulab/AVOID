function config = make_acoustic_case_config(frequencyHz)
%MAKE_ACOUSTIC_CASE_CONFIG Return parameters used for one acoustic OGSE case.
%   The values are transcribed from the final 20250724 corrected-C scripts.

arguments
    frequencyHz (1,1) double {mustBeMember(frequencyHz, [90, 120, 150])}
end

limits = struct( ...
    'frequencyHz', num2cell([90, 120, 150]), ...
    'gradientMax_Tpm', num2cell([312.566e-3, 417.130e-3, 520.943e-3]), ...
    'slewMax_Tpmpers', num2cell([168.955, 300.093, 469.318]), ...
    'targetB_sPerMm2', num2cell([810, 855, 800]));
row = limits([limits.frequencyHz] == frequencyHz);

config = common_config('acoustic', 'extreme', row);
config.rf90DurationMs = 5.3;
config.refocusingDurationMs = 4.3;
config.initialSampleCount = 600;
config.acousticFrequencyRangeHz = [20, 5000];
config.acousticCalibrationScale = 219;
config.soundPressureReferencePa = 20e-6;
end

function config = common_config(objective, protocol, row)
config = struct();
config.objective = objective;
config.protocol = protocol;
config.frequencyHz = row.frequencyHz;
config.caseId = sprintf('%s_%s_%dhz', objective, protocol, row.frequencyHz);
config.gradientMax_Tpm = row.gradientMax_Tpm;
config.slewMax_Tpmpers = row.slewMax_Tpmpers;
config.targetB_sPerMm2 = row.targetB_sPerMm2;
config.gyromagneticRatio_kHzPerT = 42.58e3;
config.timeStepSeconds = 0.1e-3;
config.echoSpacingMs = 12.5;
config.momentOrder = 1;
config.initialLobeCount = 1;
config.minimumEncodingCorrelation = 0.95;
config.maximumIterations = 500;
config.maximumFunctionEvaluations = 1e10;
config.optimizationDisplay = 'iter';
config.derivativeCheck = 'on';
end
