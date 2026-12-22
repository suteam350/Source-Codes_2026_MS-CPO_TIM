function fobj = build_objective(Bm, sensor_pos)
%BUILD_OBJECTIVE  Residual-norm objective for three magnetic dipoles.
%
%   fobj = build_objective(Bm, sensor_pos)
%     Bm         : 25x3 measured field in tesla
%     sensor_pos : 25x3 sensor coordinates in metres
%     fobj       : function handle @(param) -> scalar residual norm (T)
%
%   Forward model (shared magnetic strength B_T, unit-norm moments):
%     B(r) = B_T * ( 3 (m . d) d / |d|^5 - m / |d|^3 ),  d = r_sensor - p_target
%   Objective: sqrt(sum over all sensors and axes of squared residuals).

cache = struct('x', sensor_pos(:, 1), 'y', sensor_pos(:, 2), 'z', sensor_pos(:, 3), ...
               'Bx', Bm(:, 1), 'By', Bm(:, 2), 'Bz', Bm(:, 3));
fobj = @(param) residual_norm(param, cache);
end

function fobj_val = residual_norm(param, cache)
a1 = param(1); b1 = param(2); c1 = param(3); m1 = param(4); n1 = param(5); p1 = param(6);
a2 = param(7); b2 = param(8); c2 = param(9); m2 = param(10); n2 = param(11); p2 = param(12);
a3 = param(13); b3 = param(14); c3 = param(15); m3 = param(16); n3 = param(17); p3 = param(18);
Bt = param(19);

% Unit-norm magnetic moments (prevents unphysical magnitude drift)
mag1 = sqrt(m1^2 + n1^2 + p1^2 + eps); m1 = m1/mag1; n1 = n1/mag1; p1 = p1/mag1;
mag2 = sqrt(m2^2 + n2^2 + p2^2 + eps); m2 = m2/mag2; n2 = n2/mag2; p2 = p2/mag2;
mag3 = sqrt(m3^2 + n3^2 + p3^2 + eps); m3 = m3/mag3; n3 = n3/mag3; p3 = p3/mag3;

dx1 = cache.x - a1; dy1 = cache.y - b1; dz1 = cache.z - c1;
r1_sq = dx1.^2 + dy1.^2 + dz1.^2 + eps; r1_3 = r1_sq .* sqrt(r1_sq); r1_5 = r1_3 .* r1_sq;
term1 = 3*(m1*dx1 + n1*dy1 + p1*dz1);
Bx1 = Bt .* (term1.*dx1./r1_5 - m1./r1_3);
By1 = Bt .* (term1.*dy1./r1_5 - n1./r1_3);
Bz1 = Bt .* (term1.*dz1./r1_5 - p1./r1_3);

dx2 = cache.x - a2; dy2 = cache.y - b2; dz2 = cache.z - c2;
r2_sq = dx2.^2 + dy2.^2 + dz2.^2 + eps; r2_3 = r2_sq .* sqrt(r2_sq); r2_5 = r2_3 .* r2_sq;
term2 = 3*(m2*dx2 + n2*dy2 + p2*dz2);
Bx2 = Bt .* (term2.*dx2./r2_5 - m2./r2_3);
By2 = Bt .* (term2.*dy2./r2_5 - n2./r2_3);
Bz2 = Bt .* (term2.*dz2./r2_5 - p2./r2_3);

dx3 = cache.x - a3; dy3 = cache.y - b3; dz3 = cache.z - c3;
r3_sq = dx3.^2 + dy3.^2 + dz3.^2 + eps; r3_3 = r3_sq .* sqrt(r3_sq); r3_5 = r3_3 .* r3_sq;
term3 = 3*(m3*dx3 + n3*dy3 + p3*dz3);
Bx3 = Bt .* (term3.*dx3./r3_5 - m3./r3_3);
By3 = Bt .* (term3.*dy3./r3_5 - n3./r3_3);
Bz3 = Bt .* (term3.*dz3./r3_5 - p3./r3_3);

res_x = cache.Bx - (Bx1 + Bx2 + Bx3);
res_y = cache.By - (By1 + By2 + By3);
res_z = cache.Bz - (Bz1 + Bz2 + Bz3);
fobj_val = sqrt(sum(res_x.^2 + res_y.^2 + res_z.^2));
end
