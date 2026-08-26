%% Calculate residual eddy-current spectra for moderate 90 Hz OGSE (Fig. S12).
% The active pre- and post-refocusing OG blocks are rebuilt with the fixed
% 5.6 ms RF gap used in the manuscript retrospective analysis.  The
% spectrum is sampled at TDiff, the end of the rebuilt encoding waveform.

script_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(fileparts(script_dir));
addpath(genpath(fullfile(repo_dir, 'src')));
initialize_avoid(false);
out_dir = fullfile(repo_dir, 'results', 'analyses', 'eddy_current');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
workspace_dir = fullfile(repo_dir, 'data', 'precomputed', 'vibration', 'moderate');
axis_names = {'x', 'y', 'z'}; rf_gap_ms = 5.6; lambda_ms = (1:2500).' / 10;
metrics = table(); spectra = table();

for k = 1:numel(axis_names)
    axis_name = axis_names{k};
    file = fullfile(workspace_dir, sprintf('vibration_moderate_90hz_%s_precomputed.mat', axis_name));
    assert(exist(file, 'file') == 2, 'Missing workspace: %s', file);
    case_result = load_case_workspace(file);
    [g_original, inv, rebuild] = rebuild_waveform(case_result.original_waveform, case_result.inversion_sign, case_result.dt_s, rf_gap_ms);
    [g_optimized, ~, ~] = rebuild_waveform(case_result.optimized_waveform, case_result.inversion_sign, case_result.dt_s, rf_gap_ms);
    assert(numel(g_original) == numel(g_optimized), 'Rebuilt waveform lengths differ in %s.', file);
    tdiff_ms = numel(g_original) * case_result.dt_s * 1e3;
    ec_original = eddy_spectrum(g_original, case_result.dt_s, lambda_ms, tdiff_ms);
    ec_optimized = eddy_spectrum(g_optimized, case_result.dt_s, lambda_ms, tdiff_ms);
    b_original = case_result.metrics.b_original_s_per_mm2; b_optimized = case_result.metrics.b_optimized_s_per_mm2;
    metrics = [metrics; table(string(upper(axis_name)), tdiff_ms, b_original, b_optimized, corr(g_original, g_optimized), max(abs(ec_optimized))/max(abs(ec_original)), rms(ec_optimized)/rms(ec_original), ...
        'VariableNames', {'axis','tdiff_ms','b_original_s_per_mm2','b_optimized_s_per_mm2','waveform_correlation','ec_peak_ratio','ec_rms_ratio'})]; %#ok<AGROW>
    spectra = [spectra; table(repmat(string(upper(axis_name)),numel(lambda_ms),1),lambda_ms,ec_original,ec_optimized,abs(ec_original),abs(ec_optimized), ...
        'VariableNames', {'axis','lambda_ms','ec_original','ec_optimized','ec_abs_original','ec_abs_optimized'})]; %#ok<AGROW>

    fig = figure('Color','w','Position',[100 100 1000 720], 'Name', sprintf('Moderate 90 Hz %s eddy-current analysis', upper(axis_name)));
    t_ms = (0:numel(g_original)-1).' * case_result.dt_s * 1e3;
    subplot(2,1,1); hold on; grid on; box on;
    y_limit = 1.18 * max(abs([g_original; g_optimized])) * 1e3;
    rf_start_ms = rebuild.pre_samples * case_result.dt_s * 1e3;
    rf_end_ms = rf_start_ms + rebuild.rf_gap_samples * case_result.dt_s * 1e3;
    patch([rf_start_ms rf_end_ms rf_end_ms rf_start_ms], [-y_limit -y_limit y_limit y_limit], [0.88 0.88 0.88], ...
        'FaceAlpha', 0.35, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(t_ms,g_original*1e3,'Color',[0.85 0.325 0.098],'LineWidth',1.8);
    plot(t_ms,g_optimized*1e3,'Color',[0 0.447 0.741],'LineWidth',1.8);
    xline((rf_start_ms + rf_end_ms) / 2, '--', '180 RF', 'Color',[0.3 0.3 0.3], 'LineWidth',1.0, 'HandleVisibility','off');
    xlabel('Time (ms)', 'FontSize',14,'FontWeight','bold'); ylabel('G (mT/m)', 'FontSize',14,'FontWeight','bold');
    title(sprintf('Moderate 90 Hz %s-coil waveform, b: %.1f -> %.1f s/mm^2',upper(axis_name), b_original, b_optimized), 'FontSize',16,'FontWeight','bold');
    xlim([0 tdiff_ms]); ylim([-y_limit y_limit]);
    set(gca,'FontSize',13,'FontWeight','bold','LineWidth',1.1);
    subplot(2,1,2); hold on; grid on; box on;
    plot(lambda_ms,-ec_original*1e4,'Color',[0.85 0.325 0.098],'LineWidth',1.8);
    plot(lambda_ms,-ec_optimized*1e4,'Color',[0 0.447 0.741],'LineWidth',1.8);
    yline(0,'--','Color',[0.35 0.35 0.35],'LineWidth',1.0,'HandleVisibility','off');
    xlim([0 100]); xlabel('Decay time constant \lambda (ms)', 'FontSize',14,'FontWeight','bold'); ylabel('B_{EC}(T_{Diff}) (a.u.)', 'FontSize',14,'FontWeight','bold');
    title(sprintf('Residual eddy-current spectrum at TDiff=%.1f ms (RMS ratio: %.1f%%)',tdiff_ms,100*rms(ec_optimized)/rms(ec_original)), 'FontSize',16,'FontWeight','bold');
    legend({'Non-optimized','Vibration-optimized'},'Location','northeast','Box','off','FontSize',11);
    set(gca,'FontSize',13,'FontWeight','bold','LineWidth',1.1);
    stem = sprintf('moderate_90hz_%s_eddy_current',axis_name); savefig(fig,fullfile(out_dir,[stem '.fig'])); exportgraphics(fig,fullfile(out_dir,[stem '.png']),'Resolution',300); exportgraphics(fig,fullfile(out_dir,[stem '.pdf']),'ContentType','vector');
end
writetable(metrics,fullfile(out_dir,'eddy_current_metrics.csv')); writetable(spectra,fullfile(out_dir,'eddy_current_spectra.csv')); disp(metrics); fprintf('Saved eddy-current outputs to:\n  %s\n',out_dir);

function [g_rebuilt, inv_rebuilt, info] = rebuild_waveform(g, inv, dt, rf_gap_ms)
    g=g(:); inv=inv(:); n=min(numel(g),numel(inv)); g=g(1:n); inv=inv(1:n); threshold=max(abs(g))*1e-4; if threshold<=0, threshold=eps; end
    flip_index=find(diff(inv)~=0,1,'first')+1; indices=(1:n).';
    if isempty(flip_index), pre=find(abs(g)>threshold & inv>0); post=find(abs(g)>threshold & inv<0); else, pre=find(abs(g)>threshold & indices<flip_index); post=find(abs(g)>threshold & indices>=flip_index); end
    assert(~isempty(pre) && ~isempty(post),'Could not identify both active OG blocks.');
    pre_train=g(pre(1):pre(end)); post_train=g(post(1):post(end)); gap=max(1,round(rf_gap_ms*1e-3/dt));
    g_rebuilt=[0;pre_train;zeros(gap,1);post_train;0]; inv_rebuilt=[ones(1+numel(pre_train)+gap,1);-ones(numel(post_train)+1,1)]; info=struct('pre_samples',1+numel(pre_train),'rf_gap_samples',gap);
end
function ec = eddy_spectrum(g,dt,lambda_ms,sample_time_ms)
    idx=round(sample_time_ms*1e-3/dt); g=[g(:);zeros(max(0,idx+1-numel(g)),1)]; dg=diff(g)*2; ec=zeros(numel(lambda_ms),1);
    for q=1:numel(lambda_ms), kernel=exp(-(1:numel(dg)).'/(lambda_ms(q)*1e-3/dt)); c=conv(dg,kernel); ec(q)=c(min(idx,numel(c))); end
end
