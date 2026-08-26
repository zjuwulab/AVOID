function output_directory = prepare_output_directory(target, protocol, frequency_hz)
%PREPARE_OUTPUT_DIRECTORY Create an isolated timestamped output directory.

repository_root = get_repository_root();
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
output_directory = fullfile(repository_root, 'results', lower(target), ...
    lower(protocol), sprintf('%dhz', frequency_hz), stamp);
if ~exist(output_directory, 'dir')
    mkdir(output_directory);
end
end
