function P = mscpo_paths()
%MSCPO_PATHS  Add all package folders to the MATLAB path and return key paths.
%
%   P = mscpo_paths() returns a struct with fields root and data.
%   Call this once at the start of any script in this repository.

core_dir = fileparts(mfilename('fullpath'));
src_dir  = fileparts(core_dir);
root_dir = fileparts(src_dir);

P.root = root_dir;
P.data = fullfile(root_dir, 'data');

addpath(core_dir);
addpath(fullfile(src_dir, 'mscpo'));
addpath(root_dir);
end
