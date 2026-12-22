function angle_error = orientation_error_deg(est_ori, true_ori)
%ORIENTATION_ERROR_DEG  Angle between estimated and true moment directions (deg).
%   No absolute value is taken: with B_T > 0, H and -H produce opposite fields.

est_norm  = norm(est_ori);
true_norm = norm(true_ori);
if est_norm  < 1e-9, est_ori  = [0, 0, 1]; else, est_ori  = est_ori  / est_norm;  end
if true_norm < 1e-9, true_ori = [0, 0, 1]; else, true_ori = true_ori / true_norm; end
dot_product = dot(est_ori, true_ori);
dot_product = min(max(dot_product, -1), 1);
angle_error = acosd(dot_product);
end
