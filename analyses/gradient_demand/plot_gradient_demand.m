%% Plot analytical trapezoid-cosine OGSE gradient demand (Supporting Fig. S15).

script_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(fileparts(script_dir));
out_dir = fullfile(repo_dir, 'results', 'analyses', 'gradient_demand');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

frequency_hz = [30 60 90 120 150]; b_targets = [500 800 1000 1200];
reference_b = 1000; active_duration_s = 1 / 30; dt_s = 1e-6; edge_raster_s = 20e-6; gamma_rad = 267.513e6;
peak_gradient_mtm = nan(numel(frequency_hz), numel(b_targets));
peak_slew = nan(numel(frequency_hz), numel(b_targets)); results = table();
for ib = 1:numel(b_targets)
    for ifreq = 1:numel(frequency_hz)
        [g, t_s, g_peak, s_peak, b_actual] = make_waveform(frequency_hz(ifreq), b_targets(ib), active_duration_s, dt_s, edge_raster_s, gamma_rad);
        peak_gradient_mtm(ifreq, ib) = g_peak * 1e3; peak_slew(ifreq, ib) = s_peak;
        results = [results; table(frequency_hz(ifreq), b_targets(ib), b_actual, g_peak * 1e3, s_peak, g_peak * 1e3 * s_peak, ...
            'VariableNames', {'frequency_hz','target_b_s_per_mm2','actual_b_s_per_mm2','peak_gradient_mtm','peak_slew_tpmps','composite_demand'})]; %#ok<AGROW>
        if b_targets(ib) == reference_b, examples(ifreq) = struct('frequency_hz', frequency_hz(ifreq), 't_s', t_s, 'g_tpm', g); end %#ok<SAGROW>
    end
end

colors = lines(numel(b_targets)); fig = figure('Color','w','Position',[100 100 1180 820]); tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile; hold on; for k=1:numel(examples), plot(examples(k).t_s*1e3,examples(k).g_tpm*1e3,'LineWidth',1.2,'DisplayName',sprintf('%d Hz',examples(k).frequency_hz)); end; grid on; box on; xlim([0 active_duration_s*1e3]); xlabel('Time (ms)'); ylabel('Gradient (mT/m)'); title(sprintf('Trapezoid-cosine OGSE at b = %d s/mm^2',reference_b)); legend('Location','eastoutside');
nexttile; plot_curves(frequency_hz,peak_gradient_mtm,b_targets,colors,'Required G_{max} (mT/m)','Peak gradient demand');
nexttile; plot_curves(frequency_hz,peak_slew,b_targets,colors,'Required S_{max} (T/m/s)','Slew-rate demand');
nexttile; hold on; for ib=1:numel(b_targets), rows=results.target_b_s_per_mm2==b_targets(ib); semilogy(results.frequency_hz(rows),results.composite_demand(rows),'-o','Color',colors(ib,:),'LineWidth',1.6,'MarkerFaceColor',colors(ib,:),'DisplayName',sprintf('b = %d',b_targets(ib))); end; xline(90,'--','90 Hz','Color',[0.3 0.3 0.3],'HandleVisibility','off'); grid on; box on; xlabel('Frequency (Hz)'); ylabel('G_{max} x S_{max}'); title('Composite gradient-performance demand'); legend('Location','northwest');
writetable(results, fullfile(out_dir, 'gradient_demand_summary.csv'));
savefig(fig, fullfile(out_dir,'gradient_demand.fig')); exportgraphics(fig,fullfile(out_dir,'gradient_demand.png'),'Resolution',300); exportgraphics(fig,fullfile(out_dir,'gradient_demand.pdf'),'ContentType','vector');
fprintf('Saved analytical gradient-demand outputs to:\n  %s\n', out_dir);

function plot_curves(x, y, labels, colors, y_label, title_text)
    hold on; for k=1:numel(labels), plot(x,y(:,k),'-o','Color',colors(k,:),'LineWidth',1.6,'MarkerFaceColor',colors(k,:),'DisplayName',sprintf('b = %d',labels(k))); end; xline(90,'--','90 Hz','Color',[0.3 0.3 0.3],'HandleVisibility','off'); grid on; box on; xlabel('Frequency (Hz)'); ylabel(y_label); title(title_text); legend('Location','northwest');
end
function [g,t,gpeak,speak,b] = make_waveform(f,btarget,duration,dt_nominal,edge_raster,gamma)
    n=round(duration/dt_nominal); t=linspace(0,duration,n+1).'; dt=t(2)-t(1); ramp=max((1/(2*f)-edge_raster)/3,dt); ratio=1/(4*f*ramp); b_at_g=@(p) b_for_peak(p,f,t,ratio,gamma); upper=0.65; while b_at_g(upper)<btarget, upper=upper*1.25; end; gpeak=fzero(@(p)b_at_g(p)-btarget,[1e-6 upper]); [b,g,speak]=b_for_peak(gpeak,f,t,ratio,gamma);
end
function [b,g,speak] = b_for_peak(gpeak,f,t,ratio,gamma)
    g=gpeak*max(-1,min(1,ratio*(2/pi)*asin(sin(2*pi*f*t)))); speak=max(abs(diff(g)/(t(2)-t(1)))); q=gamma*cumtrapz(t,g); b=2*trapz(t,q.^2)/1e6;
end
