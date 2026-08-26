function result = optimize_acoustic_case(config, frf, axisLabel)
%OPTIMIZE_ACOUSTIC_CASE Optimize one gradient axis for A-weighted acoustic noise.
%   The objective and constraints follow the 20250724 corrected-C scripts.

arguments
    config (1,1) struct
    frf (1,1) struct
    axisLabel (1,:) char
end

axisLabel = validatestring(lower(axisLabel), {'x', 'y', 'z'}, mfilename, 'axisLabel');

[referenceGradient, seedInfo] = build_trapezoid_cosine_ogse(config);
problem = prepare_half_wave_problem(referenceGradient, seedInfo, config);
objective = @(x) predict_acoustic_response(x, config.timeStepSeconds, frf, axisLabel, config.acousticCalibrationScale).spl_a_db;
nonlinear = @(x) encoding_constraints(x, problem, config);
options = solver_options(config);
[halfWave, objectiveValue, exitFlag, output] = fmincon(objective, problem.start, ...
    problem.A, problem.b, problem.Aeq, problem.beq, problem.lowerBound, ...
    problem.upperBound, nonlinear, options);
optimizedGradient = assemble_full_gradient(halfWave, problem);

result = finalize_result(config, axisLabel, referenceGradient, optimizedGradient, ...
    seedInfo.inversion, objectiveValue, exitFlag, output);
result.optimizer_objective_value = objectiveValue;
result.optimizer_response = predict_acoustic_response(halfWave, config.timeStepSeconds, frf, axisLabel, config.acousticCalibrationScale);
result.reference_response = predict_acoustic_response(referenceGradient, config.timeStepSeconds, frf, axisLabel, config.acousticCalibrationScale);
result.optimized_response = predict_acoustic_response(optimizedGradient, config.timeStepSeconds, frf, axisLabel, config.acousticCalibrationScale);
result.objective_value = result.optimized_response.spl_a_db;
result.optimized_half_wave = halfWave;
result.constraint_diagnostics = make_constraint_diagnostics(optimizedGradient, problem, config);
result = add_public_result_schema(result);
end

function problem = prepare_half_wave_problem(referenceGradient, seedInfo, config)
dt = config.timeStepSeconds;
center = seedInfo.centerIndex;
afterCount = seedInfo.afterRefocusCount;
start = referenceGradient(center:center + afterCount);
lengthHalf = numel(start);
upper = config.gradientMax_Tpm * ones(lengthHalf, 1);
lower = -upper;
lower(start > 0) = 0;
upper(start < 0) = 0;
lower(start == 0) = 0;
upper(start == 0) = 0;
lower([1, end]) = 0;
upper([1, end]) = 0;

D = diff_matrix(lengthHalf, dt);
A = [D; -D];
b = config.slewMax_Tpmpers * ones(size(A, 1), 1);
time = (0:lengthHalf - 1).' * dt;
momentRows = zeros(config.momentOrder + 1, lengthHalf);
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

function [c, ceq] = encoding_constraints(x, problem, config)
candidate = assemble_full_gradient(x, problem);
referenceM0 = cumsum(problem.referenceGradient .* problem.inversion) * config.timeStepSeconds;
candidateM0 = cumsum(candidate .* problem.inversion) * config.timeStepSeconds;
referenceSpectrum = one_hz_spectrum(referenceM0, config.timeStepSeconds);
candidateSpectrum = one_hz_spectrum(candidateM0, config.timeStepSeconds);
c = config.minimumEncodingCorrelation - corr(referenceSpectrum, candidateSpectrum);
halfInversion = problem.inversion(problem.centerIndex:end);
q = cumsum(x .* halfInversion) * config.timeStepSeconds;
halfB = (config.gyromagneticRatio_kHzPerT * 2 * pi) ^ 2 * sum(q .^ 2) * config.timeStepSeconds;
ceq = -halfB + 0.5 * config.targetB_sPerMm2;
end

function gradient = assemble_full_gradient(halfWave, problem)
gradient = zeros(problem.sampleCount, 1);
gradient(problem.centerIndex + 1:problem.centerIndex + problem.afterCount) = halfWave(2:end);
first = problem.centerIndex - problem.afterCount - problem.refocusingSamples;
last = problem.centerIndex - problem.refocusingSamples;
gradient(first:last) = gradient(problem.centerIndex:end);
end

function A = diff_matrix(n, dt)
A = diag(-ones(n, 1)) + diag(ones(n - 1, 1), 1);
A = A(1:end - 1, :) / dt;
end

function values = one_hz_spectrum(data, dt)
n = numel(data);
nfft = 2 ^ nextpow2(n);
oneSided = abs(fft(data, nfft) * 2 / n);
oneSided = oneSided(1:nfft / 2 + 1);
values = 1000 * abs(interp(oneSided, round(1 / (dt * nfft))));
end

function options = solver_options(config)
options = optimset('Algorithm', 'sqp', 'Display', config.optimizationDisplay, ...
    'GradObj', 'off', 'ScaleProblem', 'obj-and-constr', ...
    'DerivativeCheck', config.derivativeCheck, 'MaxIter', config.maximumIterations, ...
    'MaxFunEvals', config.maximumFunctionEvaluations, 'LargeScale', 'on', ...
    'AlwaysHonorConstraints', 'none', 'TolFun', 1e-17, 'TolX', 3e-17, ...
    'TolCon', 1e-8);
end

function result = finalize_result(config, axisLabel, reference, optimized, inversion, objectiveValue, exitFlag, output)
result = struct();
result.config = config;
result.axis_label = lower(axisLabel);
result.reference_gradient = reference;
result.optimized_gradient = optimized;
result.inversion_sign = inversion;
result.time_step_seconds = config.timeStepSeconds;
result.exit_flag = exitFlag;
result.solver_output = output;
result.objective_value = objectiveValue;
result.reference_moments = compute_moments_and_bvalue(reference, inversion, config.timeStepSeconds, config.gyromagneticRatio_kHzPerT);
result.optimized_moments = compute_moments_and_bvalue(optimized, inversion, config.timeStepSeconds, config.gyromagneticRatio_kHzPerT);
result.encoding_spectrum = compute_encoding_spectrum(reference, optimized, inversion, config.timeStepSeconds);
end

function result = add_public_result_schema(result)
% Stable fields consumed by example runners and plotting scripts.
result.original_waveform = result.reference_gradient;
result.optimized_waveform = result.optimized_gradient;
result.dt_s = result.time_step_seconds;
result.optimizer_output = result.solver_output;
result.metrics = struct('b_original_s_per_mm2', result.reference_moments.b_value_s_per_mm2, ...
    'b_optimized_s_per_mm2', result.optimized_moments.b_value_s_per_mm2, ...
    'pearson_r', result.encoding_spectrum.pearson_r);
end

function diagnostics = make_constraint_diagnostics(gradient, problem, config)
inversion = problem.inversion;
moments = compute_moments_and_bvalue(gradient, inversion, config.timeStepSeconds, config.gyromagneticRatio_kHzPerT);
reference_m0 = cumsum(problem.referenceGradient .* inversion) * config.timeStepSeconds;
candidate_m0 = cumsum(gradient .* inversion) * config.timeStepSeconds;
correlation = corr(one_hz_spectrum(reference_m0, config.timeStepSeconds), one_hz_spectrum(candidate_m0, config.timeStepSeconds));
diagnostics = struct('peak_gradient_Tpm', max(abs(gradient)), ...
    'peak_slew_Tpmpers', max(abs(diff(gradient))) / config.timeStepSeconds, ...
    'b_residual_s_per_mm2', moments.b_value_s_per_mm2 - config.targetB_sPerMm2, ...
    'encoding_correlation', correlation, 'encoding_correlation_margin', correlation - config.minimumEncodingCorrelation, ...
    'terminal_m0', moments.m0(end), 'terminal_m1', moments.m1(end));
end
