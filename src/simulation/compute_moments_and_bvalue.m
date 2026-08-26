function result = compute_moments_and_bvalue(waveform, inversion, dt, gammaHzPerT)
%COMPUTE_MOMENTS_AND_BVALUE Calculate cumulative M0/M1/M2 and b-value.

arguments
    waveform (:,1) double
    inversion (:,1) double
    dt (1,1) double {mustBePositive}
    gammaHzPerT (1,1) double {mustBePositive} = 42.58e3
end
if numel(waveform) ~= numel(inversion)
    error('AVOID:Moments', 'waveform and inversion must have equal lengths.');
end
t = (0:numel(waveform) - 1).' * dt;
effectiveGradient = waveform .* inversion;
q = cumsum(effectiveGradient) * dt;
result = struct('time_seconds', t, 'effective_gradient', effectiveGradient, ...
    'm0', gammaHzPerT * cumsum(effectiveGradient) * dt, ...
    'm1', gammaHzPerT * cumsum(t .* effectiveGradient) * dt, ...
    'm2', gammaHzPerT * cumsum((t .^ 2) .* effectiveGradient) * dt, ...
    'b_value_s_per_mm2', (gammaHzPerT * 2 * pi) ^ 2 * sum(q .^ 2) * dt);
end
