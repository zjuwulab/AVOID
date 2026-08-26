function repository_root = get_repository_root()
%GET_REPOSITORY_ROOT Return the absolute path of the AVOID repository.

this_file = mfilename('fullpath');
repository_root = fileparts(fileparts(fileparts(this_file)));
end
