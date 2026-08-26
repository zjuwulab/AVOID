function result = optimize_vibration_case(config, frf, axisLabel)
%OPTIMIZE_VIBRATION_CASE Optimize one gradient axis for modeled vibration.
%   The target, b-value/correlation constraints, and monotonic lobe controls
%   follow the 20250724 vibration optimization scripts.

arguments
    config (1,1) struct
    frf (1,1) struct
    axisLabel (1,:) char
end

axisLabel = validatestring(lower(axisLabel), {'x', 'y', 'z'}, mfilename, 'axisLabel');

[referenceGradient, seedInfo] = build_trapezoid_cosine_ogse(config);
problem = prepare_vibration_problem(referenceGradient, seedInfo, config);
objective = @(x) predict_vibration_response(x, config.timeStepSeconds, frf, axisLabel, config).objective_value;
nonlinear = @(x) vibration_constraints(x, problem, config);
options = vibration_solver_options(config);
[halfWave, objectiveValue, exitFlag, output] = fmincon(objective, problem.start, ...
    problem.A, problem.b, problem.Aeq, problem.beq, problem.lowerBound, ...
    problem.upperBound, nonlinear, options);
optimizedGradient = assemble_vibration_gradient(halfWave, problem);

result = struct();
result.config = config;
result.axis_label = lower(axisLabel);
result.reference_gradient = referenceGradient;
result.optimized_gradient = optimizedGradient;
result.inversion_sign = seedInfo.inversion;
result.time_step_seconds = config.timeStepSeconds;
result.exit_flag = exitFlag;
result.solver_output = output;
result.optimizer_objective_value = objectiveValue;
result.reference_moments = compute_moments_and_bvalue(referenceGradient, seedInfo.inversion, config.timeStepSeconds, config.gyromagneticRatio_kHzPerT);
result.optimized_moments = compute_moments_and_bvalue(optimizedGradient, seedInfo.inversion, config.timeStepSeconds, config.gyromagneticRatio_kHzPerT);
result.encoding_spectrum = compute_encoding_spectrum(referenceGradient, optimizedGradient, seedInfo.inversion, config.timeStepSeconds);
result.reference_response = predict_vibration_response(referenceGradient, config.timeStepSeconds, frf, axisLabel, config);
result.optimized_response = predict_vibration_response(optimizedGradient, config.timeStepSeconds, frf, axisLabel, config);
result.optimizer_response = predict_vibration_response(halfWave, config.timeStepSeconds, frf, axisLabel, config);
result.objective_value = result.optimized_response.objective_value;
result.original_waveform = result.reference_gradient;
result.optimized_waveform = result.optimized_gradient;
result.dt_s = result.time_step_seconds;
result.optimizer_output = result.solver_output;
result.metrics = struct('b_original_s_per_mm2', result.reference_moments.b_value_s_per_mm2, ...
    'b_optimized_s_per_mm2', result.optimized_moments.b_value_s_per_mm2, ...
    'pearson_r', result.encoding_spectrum.pearson_r);
result.optimized_half_wave = halfWave;
result.constraint_diagnostics = make_constraint_diagnostics(optimizedGradient, problem, config);
end

function problem = prepare_vibration_problem(referenceGradient, seedInfo, config)
dt = config.timeStepSeconds;
center = seedInfo.centerIndex;
afterCount = seedInfo.afterRefocusCount;
start = referenceGradient(center:center + afterCount);
n = numel(start);
upper = config.gradientMax_Tpm * ones(n, 1);
lower = -upper;
lower(start > 0) = 0;
upper(start < 0) = 0;
lower(start == 0) = 0;
upper(start == 0) = 0;
lower([1, end]) = 0;
upper([1, end]) = 0;

D = vibration_diff_matrix(n, dt);
A = [D; -D];
b = config.slewMax_Tpmpers * ones(size(A, 1), 1);
lobeControl = monotonic_lobe_control(D, start, seedInfo);
A = [A; D .* lobeControl];
b = [b; zeros(n - 1, 1)];
time = (0:n - 1).' * dt;
momentRows = zeros(config.momentOrder + 1, n);
for order = 0:config.momentOrder
    momentRows(order + 1, :) = (time .^ order).';
end
problem = struct('start', start, 'upperBound', upper, 'lowerBound', lower, ...
    'A', A, 'b', b, 'Aeq', config.gyromagneticRatio_kHzPerT * dt * momentRows, ...
    'beq', zeros(config.momentOrder + 1, 1), 'centerIndex', center, ...
    'afterCount', afterCount, 'refocusingSamples', seedInfo.refocusingSamples, ...
    'sampleCount', numel(referenceGradient), 'referenceGradient', referenceGradient, ...
    'inversion', seedInfo.inversion);
end

function control = monotonic_lobe_control(D, start, seedInfo)
reversed = flip(start);
lastZeroLength = find(reversed ~= 0, 1, 'first') - 1;
if isempty(lastZeroLength)
    error('AVOID:VibrationOptimization', 'The initial OGSE seed is all zeros.');
end
ramp = seedInfo.rampSamples;
plateauFull = seedInfo.fullPlateauSamples;
plateauHalf = seedInfo.halfPlateauSamples;
firstRampUp = ramp + 1;
lastRampDown = firstRampUp;
halfPlateauFullA = ceil(plateauFull / 2);
halfPlateauFullB = plateauFull - halfPlateauFullA;
halfPlateauHalfA = ceil(plateauHalf / 2);
halfPlateauHalfB = ceil(plateauHalf) - halfPlateauHalfA;
control = ones(size(D));
control(1:firstRampUp + halfPlateauHalfA, :) = -1;
startLast = size(control, 1) - halfPlateauHalfB - lastRampDown - lastZeroLength + 1;
control(startLast:end, :) = 1;
plusOne = firstRampUp + halfPlateauHalfA + 1;
control(plusOne:plusOne + 2 * ramp + halfPlateauFullA + halfPlateauHalfA - 1, :) = 1;
plusTwo = size(control, 1) - halfPlateauHalfB - lastRampDown - (lastZeroLength - 1) - 1;
control(plusTwo - 2 * ramp - halfPlateauFullB - halfPlateauHalfB:plusTwo - 1, :) = -1;
upDownStart = plusOne + 2 * ramp + halfPlateauFullA + halfPlateauHalfA;
upDownEnd = plusTwo - 2 * ramp - halfPlateauFullB - halfPlateauHalfB;
numberUpDown = 2 * (2 * ramp + halfPlateauFullA + halfPlateauFullB);
numberUp = 2 * ramp + halfPlateauFullA + halfPlateauFullB;
numberDown = numberUp;
for index = 1:floor(seedInfo.lobeCount / 2)
    first = upDownStart + (index - 1) * numberUpDown;
    control(first:first + numberUp - 1, :) = -1;
    second = first + numberUp;
    control(second:second + numberDown - 1, :) = 1;
end
if upDownEnd < upDownStart - 1
    error('AVOID:VibrationOptimization', 'Invalid monotonic lobe-control bounds.');
end
end

function [c, ceq] = vibration_constraints(x, problem, config)
candidate = assemble_vibration_gradient(x, problem);
referenceM0 = cumsum(problem.referenceGradient .* problem.inversion) * config.timeStepSeconds;
candidateM0 = cumsum(candidate .* problem.inversion) * config.timeStepSeconds;
c = config.minimumEncodingCorrelation - corr(vibration_one_hz_spectrum(referenceM0, config.timeStepSeconds), ...
    vibration_one_hz_spectrum(candidateM0, config.timeStepSeconds));
halfInversion = problem.inversion(problem.centerIndex:end);
q = cumsum(x .* halfInversion) * config.timeStepSeconds;
halfB = (config.gyromagneticRatio_kHzPerT * 2 * pi) ^ 2 * sum(q .^ 2) * config.timeStepSeconds;
ceq = -halfB + 0.5 * config.targetB_sPerMm2;
end

function gradient = assemble_vibration_gradient(halfWave, problem)
gradient = zeros(problem.sampleCount, 1);
gradient(problem.centerIndex + 1:problem.centerIndex + problem.afterCount) = halfWave(2:end);
first = problem.centerIndex - problem.afterCount - problem.refocusingSamples;
last = problem.centerIndex - problem.refocusingSamples;
gradient(first:last) = gradient(problem.centerIndex:end);
end

function D = vibration_diff_matrix(n, dt)
D = diag(-ones(n, 1)) + diag(ones(n - 1, 1), 1);
D = D(1:end - 1, :) / dt;
end

function values = vibration_one_hz_spectrum(data, dt)
n = numel(data);
nfft = 2 ^ nextpow2(n);
oneSided = abs(fft(data, nfft) * 2 / n);
oneSided = oneSided(1:nfft / 2 + 1);
values = 1000 * abs(interp(oneSided, round(1 / (dt * nfft))));
end

function options = vibration_solver_options(config)
options = optimset('Algorithm', 'sqp', 'Display', config.optimizationDisplay, ...
    'GradObj', 'off', 'ScaleProblem', 'obj-and-constr', ...
    'DerivativeCheck', config.derivativeCheck, 'MaxIter', config.maximumIterations, ...
    'MaxFunEvals', config.maximumFunctionEvaluations, 'LargeScale', 'on', ...
    'AlwaysHonorConstraints', 'none', 'TolFun', 1e-17, 'TolX', 3e-17, ...
    'TolCon', 1e-8);
end

function diagnostics = make_constraint_diagnostics(gradient, problem, config)
inversion = problem.inversion;
moments = compute_moments_and_bvalue(gradient, inversion, config.timeStepSeconds, config.gyromagneticRatio_kHzPerT);
reference_m0 = cumsum(problem.referenceGradient .* inversion) * config.timeStepSeconds;
candidate_m0 = cumsum(gradient .* inversion) * config.timeStepSeconds;
correlation = corr(vibration_one_hz_spectrum(reference_m0, config.timeStepSeconds), ...
    vibration_one_hz_spectrum(candidate_m0, config.timeStepSeconds));
diagnostics = struct('peak_gradient_Tpm', max(abs(gradient)), ...
    'peak_slew_Tpmpers', max(abs(diff(gradient))) / config.timeStepSeconds, ...
    'b_residual_s_per_mm2', moments.b_value_s_per_mm2 - config.targetB_sPerMm2, ...
    'encoding_correlation', correlation, 'encoding_correlation_margin', correlation - config.minimumEncodingCorrelation, ...
    'terminal_m0', moments.m0(end), 'terminal_m1', moments.m1(end));
end
