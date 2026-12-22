function [labels, poses] = load_ground_truth()
%LOAD_GROUND_TRUTH  Read the 40 reference configurations.
%
%   [labels, poses] = load_ground_truth()
%     labels : 40x1 cellstr, configuration labels (match the data file names)
%     poses  : 40x18 matrix, rows are [x1 y1 z1 mx1 my1 mz1, ..., x3 y3 z3 mx3 my3 mz3]
%              positions in metres and moment vectors in the file's original
%              reference scale (normalized before scoring).

P = mscpo_paths();
fn = fullfile(P.data, 'ground_truth.csv');
opts = detectImportOptions(fn);
opts = setvartype(opts, 'label', 'string');
T = readtable(fn, opts);
labels = cellstr(T.label);
poses  = table2array(T(:, 2:end));
end
