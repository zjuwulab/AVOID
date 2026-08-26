function run_safe_pns_comparison(target, protocol, frequency_hz, safe_root)
%RUN_SAFE_PNS_COMPARISON Make a relative PNS comparison with an external SAFE install.
% SAFE is an external MATLAB dependency. This routine preserves the manuscript
% scope: relative before/after comparison, not vendor PNS monitoring.

arguments
    target (1,:) char {mustBeMember(target, {'acoustic','vibration'})}
    protocol (1,:) char {mustBeMember(protocol, {'extreme','moderate'})}
    frequency_hz (1,1) double {mustBeMember(frequency_hz, [90 120])}
    safe_root (1,1) string = ""
end

script_dir = fileparts(mfilename('fullpath'));
repo_dir = fileparts(fileparts(script_dir));
addpath(genpath(fullfile(repo_dir, 'src')));
initialize_avoid(false);
if strlength(safe_root) == 0, safe_root = string(getenv('SAFE_ROOT')); end
if strlength(safe_root) == 0
    safe_root = string(fullfile(repo_dir, 'external', 'safe_pns_prediction'));
end
if exist(safe_root, 'dir') ~= 7 || exist(fullfile(safe_root, 'safe_gwf_to_pns.m'), 'file') ~= 2
    fprintf(['SAFE is not configured. Install a compatible SAFE release, then set\n' ...
        'safe_root in this script or the SAFE_ROOT environment variable.\n' ...
        'See external/SAFE_DEPENDENCY.md.\n']);
    return;
end
addpath(char(safe_root));
assert(exist('safe_example_hw', 'file') == 2 && exist('safe_gwf_to_pns', 'file') == 2, ...
    'The supplied SAFE installation is missing expected MATLAB functions.');

axis_names = {'x','y','z'}; original = cell(1,3); optimized = cell(1,3); dt_values = zeros(1,3);
for k = 1:3
    if strcmp(target, 'acoustic')
        file = fullfile(repo_dir, 'data', 'precomputed', 'acoustic', sprintf('%s_%s_%dhz_%s_precomputed.mat', target, protocol, frequency_hz, axis_names{k}));
    else
        file = fullfile(repo_dir, 'data', 'precomputed', 'vibration', protocol, sprintf('%s_%s_%dhz_%s_precomputed.mat', target, protocol, frequency_hz, axis_names{k}));
    end
    assert(exist(file, 'file') == 2, 'Missing workspace: %s', file);
    case_result = load_case_workspace(file);
    original{k} = rebuild_waveform(case_result.original_waveform, case_result.inversion_sign, case_result.dt_s, 5.6);
    optimized{k} = rebuild_waveform(case_result.optimized_waveform, case_result.inversion_sign, case_result.dt_s, 5.6);
    dt_values(k) = case_result.dt_s;
end
assert(max(abs(dt_values - dt_values(1))) < 1e-12, 'All axis workspaces must use the same raster time.');
dt = dt_values(1); n = max([cellfun(@numel, original), cellfun(@numel, optimized)]);
g_original = zeros(n,3); g_optimized = zeros(n,3);
for k=1:3, g_original(1:numel(original{k}),k)=original{k}; g_optimized(1:numel(optimized{k}),k)=optimized{k}; end
rf = ones(n,1); rf(round(n/2):end) = -1;

g0_mtm = [28.3 14.4 23.6]; chronaxie_ms = [0.139 0.026 0.119]; rheobase = g0_mtm ./ chronaxie_ms;
hw = safe_example_hw(); fields = {'x','y','z'};
for k=1:3, hw.(fields{k}).stim_limit=rheobase(k); hw.(fields{k}).stim_thresh=0.8*rheobase(k); hw.(fields{k}).g_scale=1; end
[pns_original_axis, ~] = safe_gwf_to_pns(g_original, rf, dt, hw, 1);
[pns_optimized_axis, ~] = safe_gwf_to_pns(g_optimized, rf, dt, hw, 1);
pns_original = sqrt(sum(pns_original_axis.^2,2)); pns_optimized = sqrt(sum(pns_optimized_axis.^2,2));

out_dir = fullfile(repo_dir,'results','analyses','pns'); if ~exist(out_dir,'dir'), mkdir(out_dir); end
stem = sprintf('%s_%s_%dhz_relative_safe_pns',target,protocol,frequency_hz);
fig=figure('Color','w','Position',[100 100 900 470],'Name',stem); t_ms=(0:n-1).'*dt*1e3;
plot(t_ms,pns_original,'Color',[0.85 0.325 0.098],'LineWidth',1.4); hold on; plot(t_ms,pns_optimized,'Color',[0 0.447 0.741],'LineWidth',1.4); grid on; box on; xlabel('Time (ms)'); ylabel('Relative PNS index'); title(sprintf('Relative SAFE PNS: %s %s %d Hz',target,protocol,frequency_hz)); legend({'Non-optimized','Optimized'},'Location','best','Box','off');
savefig(fig,fullfile(out_dir,[stem '.fig'])); exportgraphics(fig,fullfile(out_dir,[stem '.png']),'Resolution',300); exportgraphics(fig,fullfile(out_dir,[stem '.pdf']),'ContentType','vector');
summary=table(max(pns_original),max(pns_optimized),max(pns_optimized)/max(pns_original),rms(pns_original),rms(pns_optimized),rms(pns_optimized)/rms(pns_original), ...
    'VariableNames',{'peak_original','peak_optimized','peak_ratio','rms_original','rms_optimized','rms_ratio'});
writetable(summary,fullfile(out_dir,[stem '_summary.csv'])); disp(summary);
end

function g_rebuilt = rebuild_waveform(g, inv, dt, rf_gap_ms)
g=g(:); inv=inv(:); n=min(numel(g),numel(inv)); g=g(1:n); inv=inv(1:n); threshold=max(abs(g))*1e-4; if threshold<=0,threshold=eps;end
flip_index=find(diff(inv)~=0,1,'first')+1; indices=(1:n).'; if isempty(flip_index),pre=find(abs(g)>threshold & inv>0);post=find(abs(g)>threshold & inv<0);else,pre=find(abs(g)>threshold & indices<flip_index);post=find(abs(g)>threshold & indices>=flip_index);end
assert(~isempty(pre)&&~isempty(post),'Could not identify both active OG blocks.'); gap=max(1,round(rf_gap_ms*1e-3/dt)); g_rebuilt=[0;g(pre(1):pre(end));zeros(gap,1);g(post(1):post(end));0];
end
