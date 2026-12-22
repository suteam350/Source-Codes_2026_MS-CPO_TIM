function R = score_solution(bestX, true_positions)
%SCORE_SOLUTION  Assign estimated dipoles to true targets and compute errors.
%
%   R = score_solution(bestX, true_positions)
%     bestX          : 1x19 parameter vector returned by an optimizer
%     true_positions : 3x6 matrix, rows [x y z mx my mz], metres
%
%   Output struct R:
%     pos_err_mm   : 1x3 position error per target (mm)
%     ori_err_deg  : 1x3 orientation error per target (deg)
%     is_success   : true iff every target satisfies |dx|<15 mm, |dy|<15 mm,
%                    |dz|<10 mm (a trial succeeds only if all targets pass)
%     axis_err_mm  : 3x3 absolute error per target (rows) and axis (cols), mm
%     Ep_run       : mean position error over the three targets (mm)
%     Eo_run       : mean orientation error over the three targets (deg)
%     assignment   : final assignment, true target i <-> estimate assignment(i)
%     matched_pos  : 3x3 matched estimated positions (m)
%     matched_ori  : 3x3 matched estimated moment vectors
%     n_correct    : number of targets within 100 mm and 20 deg

if ~isequal(size(true_positions), [3 6])
    error('score_solution:badTruth', 'true_positions must be 3x6');
end
bestX = bestX(:)';
est_targets = [bestX(1:6); bestX(7:12); bestX(13:18)];

% ---- Pass 1: exhaustive 3! assignment minimizing 10*pos(m) + ori(rad)/pi ----
perms_list = perms(1:3);
min_cost = inf;
best_assignment = 1:3;
for p = 1:size(perms_list, 1)
    current_cost = 0;
    for i = 1:3
        j = perms_list(p, i);
        pos_dist = norm(est_targets(j, 1:3) - true_positions(i, 1:3));
        ori_diff = orientation_error_deg(est_targets(j, 4:6), true_positions(i, 4:6)) * pi/180;
        current_cost = current_cost + pos_dist * 10 + ori_diff / pi;
    end
    if current_cost < min_cost
        min_cost = current_cost;
        best_assignment = perms_list(p, :);
    end
end
assignment = best_assignment;

matched_est_targets = zeros(3, 6);
for i = 1:3
    matched_est_targets(i, :) = est_targets(assignment(i), :);
end

% ---- First-pass errors and count of correct targets ----
pos_errors = zeros(1, 3);
ori_errors = zeros(1, 3);
match_correct_count = 0;
max_pos_error = 100;
max_ori_error = 20;
for i = 1:3
    pos_errors(i) = norm(matched_est_targets(i, 1:3) - true_positions(i, 1:3)) * 1000;
    ori_errors(i) = orientation_error_deg(matched_est_targets(i, 4:6), true_positions(i, 4:6));
    if pos_errors(i) <= max_pos_error && ori_errors(i) <= max_ori_error
        match_correct_count = match_correct_count + 1;
    end
end

% ---- Pass 2: if at most one target matched, re-match on count first, cost second ----
if match_correct_count <= 1
    best_new_cost = inf;
    best_new_assignment = assignment;
    for p = 1:size(perms_list, 1)
        current_new_cost = 0;
        temp_match_count = 0;
        temp_pos_errors = zeros(1, 3);
        temp_ori_errors = zeros(1, 3);
        for i = 1:3
            j = perms_list(p, i);
            pos_dist = norm(est_targets(j, 1:3) - true_positions(i, 1:3));
            ori_diff = orientation_error_deg(est_targets(j, 4:6), true_positions(i, 4:6)) * pi/180;
            current_new_cost = current_new_cost + pos_dist * 10 + ori_diff / pi;
            temp_pos_errors(i) = pos_dist * 1000;
            temp_ori_errors(i) = ori_diff * 180/pi;
            if temp_pos_errors(i) <= max_pos_error && temp_ori_errors(i) <= max_ori_error
                temp_match_count = temp_match_count + 1;
            end
        end
        if temp_match_count > match_correct_count || ...
                (temp_match_count == match_correct_count && current_new_cost < best_new_cost)
            best_new_cost = current_new_cost;
            best_new_assignment = perms_list(p, :);
            match_correct_count = temp_match_count;
            pos_errors = temp_pos_errors;
            ori_errors = temp_ori_errors;
        end
    end
    assignment = best_new_assignment;
    for i = 1:3
        matched_est_targets(i, :) = est_targets(assignment(i), :);
    end
end

matched_est_pos = matched_est_targets(:, 1:3);
matched_est_ori = matched_est_targets(:, 4:6);
avg_pos_error = mean(pos_errors);
avg_ori_error = mean(ori_errors);

% ---- Success criterion (metres; equality counts as failure) ----
err_m = abs(matched_est_pos - true_positions(:, 1:3));
is_success = ~any(err_m(:, 1) >= 0.015 | err_m(:, 2) >= 0.015 | err_m(:, 3) >= 0.010);

R.pos_err_mm  = pos_errors;
R.ori_err_deg = ori_errors;
R.is_success  = is_success;
R.axis_err_mm = err_m * 1000;
R.Ep_run      = avg_pos_error;
R.Eo_run      = avg_ori_error;
R.assignment  = assignment;
R.matched_pos = matched_est_pos;
R.matched_ori = matched_est_ori;
R.n_correct   = match_correct_count;
end
