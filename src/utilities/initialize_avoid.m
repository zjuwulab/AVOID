function repository_root = initialize_avoid(require_optimization_toolbox)
%INITIALIZE_AVOID Add source folders and optionally verify fmincon.

if nargin < 1
    require_optimization_toolbox = false;
end
repository_root = get_repository_root();
addpath(genpath(fullfile(repository_root, 'src')));
if require_optimization_toolbox
    assert(exist('fmincon', 'file') == 2, ...
        'Optimization Toolbox is required to recompute an optimization case.');
end
end
