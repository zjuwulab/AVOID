function workspace_file = case_workspace_path(target, protocol, frequency_hz, axis_label, data_source)
%CASE_WORKSPACE_PATH Return the named precomputed or recomputed workspace path.

if nargin < 5
    data_source = 'precomputed';
end
root = get_repository_root();
target = lower(target);
protocol = lower(protocol);
axis_label = lower(axis_label);
stem = sprintf('%s_%s_%dhz_%s_%s.mat', target, protocol, frequency_hz, axis_label, data_source);
if strcmpi(data_source, 'precomputed')
    if strcmpi(target, 'acoustic')
        workspace_file = fullfile(root, 'data', 'precomputed', 'acoustic', stem);
    else
        workspace_file = fullfile(root, 'data', 'precomputed', 'vibration', protocol, stem);
    end
else
    error('Recomputed workspaces are selected from the run-specific results directory.');
end
end
