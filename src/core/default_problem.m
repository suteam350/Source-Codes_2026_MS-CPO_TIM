function prob = default_problem()
%DEFAULT_PROBLEM  Sensor geometry and search bounds of the 3-target problem.
%
%   prob = default_problem() returns
%     prob.sensor_pos : 25x3 sensor coordinates in metres, in channel order
%     prob.lb, prob.ub : 1x19 search bounds [x y z mx my mz] x3, B_T
%     prob.dim          : 19
%
%   Parameter vector layout:
%     [x1 y1 z1 mx1 my1 mz1, x2 y2 z2 mx2 my2 mz2, x3 y3 z3 mx3 my3 mz3, B_T]
%   Positions are in metres, moments are direction parameters normalized to
%   unit norm by the objective, and B_T is in tesla.

P = mscpo_paths();
T = readtable(fullfile(P.data, 'sensor_positions.csv'));
sensor_pos = [T.x_m, T.y_m, T.z_m];

Bt_guess = 7.0555e-08;   % shared magnetic strength guess (T)

lb = [repmat([-0.08, -0.08, 0.0, -1, -1, -1], 1, 3), Bt_guess - 3e-8];
ub = [repmat([ 0.08,  0.08, 0.3,  1,  1,  1], 1, 3), Bt_guess + 3e-8];

prob = struct('sensor_pos', sensor_pos, 'lb', lb, 'ub', ub, 'dim', 19);
end
