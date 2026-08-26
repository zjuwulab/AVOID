function save_figure_outputs(figure_handle, output_directory, base_name)
%SAVE_FIGURE_OUTPUTS Save an open figure in publication and editable formats.

if ~exist(output_directory, 'dir')
    mkdir(output_directory);
end
exportgraphics(figure_handle, fullfile(output_directory, [base_name '.png']), ...
    'Resolution', 300);
exportgraphics(figure_handle, fullfile(output_directory, [base_name '.pdf']), ...
    'ContentType', 'vector');
savefig(figure_handle, fullfile(output_directory, [base_name '.fig']));
end
