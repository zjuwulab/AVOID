function case_result = load_case_workspace(workspace_file)
%LOAD_CASE_WORKSPACE Load a released reference or recomputed case result.

assert(exist(workspace_file, 'file') == 2, 'Workspace not found: %s', workspace_file);
loaded = load(workspace_file, 'case_result');
assert(isfield(loaded, 'case_result'), ...
    'Workspace %s does not contain the released case_result structure.', workspace_file);
case_result = loaded.case_result;
required = {'original_waveform', 'optimized_waveform', 'dt_s', 'inversion_sign', 'metrics'};
assert(all(isfield(case_result, required)), ...
    'Workspace %s is missing required released-result fields.', workspace_file);
end
