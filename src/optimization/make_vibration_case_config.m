function config = make_vibration_case_config(frequencyHz, protocol)
%MAKE_VIBRATION_CASE_CONFIG Return parameters used for one vibration OGSE case.
%   Values follow the corresponding 20250724 vibration optimization script.

arguments
    frequencyHz (1,1) double {mustBeMember(frequencyHz, [90, 120, 150])}
    protocol (1,:) char {mustBeMember(protocol, {'extreme', 'moderate'})} = 'extreme'
end

switch protocol
    case 'extreme'
        if frequencyHz == 90
            limit = [312.566e-3, 168.955, 790];
        elseif frequencyHz == 120
            limit = [417.130e-3, 300.093, 800];
        else
            limit = [520.943e-3, 469.318, 750];
        end
    case 'moderate'
        if frequencyHz == 90
            limit = [221.017e-3, 119.469, 400];
        elseif frequencyHz == 120
            limit = [231.263e-3, 166.377, 250];
        else
            error('No moderate 150 Hz vibration case was used in the manuscript.');
        end
end

config = struct();
config.objective = 'vibration';
config.protocol = protocol;
config.frequencyHz = frequencyHz;
config.caseId = sprintf('vibration_%s_%dhz', protocol, frequencyHz);
config.gradientMax_Tpm = limit(1);
config.slewMax_Tpmpers = limit(2);
config.targetB_sPerMm2 = limit(3);
config.gyromagneticRatio_kHzPerT = 42.58e3;
config.timeStepSeconds = 0.1e-3;
config.echoSpacingMs = 12.5;
config.rf90DurationMs = 3.5;
config.refocusingDurationMs = 5.5;
config.momentOrder = 1;
config.initialLobeCount = 1;
config.initialSampleCount = 1500;
config.minimumEncodingCorrelation = 0.95;
config.maximumIterations = 500;
config.maximumFunctionEvaluations = 1e10;
config.optimizationDisplay = 'iter';
config.derivativeCheck = 'on';
config.vibrationFrequencyRangeHz = [10, 500];
config.vibrationRepetitionTimeSeconds = 0.5;
config.vibrationCalibrationScale = 1000;
config.lowFrequencyWeightCutoffHz = 150;
config.lowFrequencyWeight = 10;
end
