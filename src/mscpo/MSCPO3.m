

function [fMin, bestX, curve, t] = MSCPO3(pop_num, Max_iter, lb, ub, dim, fobj)
% MS-CPO: block-separated spherical-manifold orthogonal refinement.
% Combines physical block isolation with population-diversity-aware adaptive
% steps. The Stage-A global search and initialization adapt the Crested
% Porcupine Optimizer (CPO); see THIRD_PARTY_NOTICES.md.

local_strategy_idx = 25; 
tail_duration = 140; %140
macro_limit = Max_iter - tail_duration; 
s2_limit = 0.8 * Max_iter; 
Conv_curve = zeros(1, Max_iter); 
ub = ub .* ones(1, dim); 
lb = lb .* ones(1, dim);

N = pop_num; alpha = 0.2; Tf = 0.8;
X = initialization(pop_num, dim, ub, lb);
fitness = zeros(1, pop_num);
for i = 1:pop_num
    fitness(i) = fobj(X(i, :)); 
end
[Gb_Fit, best_idx] = min(fitness); 
Gb_Sol = X(best_idx, :); 
Xp = X;
t_start = clock;
domain_span = ub - lb; 

% ----- Stage B (CRPE) core variables -----
spatial_bt_dims = [1:3, 7:9, 13:15]; 
flip_idx  = {4:6;   10:12; [4:6, 10:12];   16:18; [4:6, 16:18]; [10:12, 16:18]; [4:6, 10:12, 16:18]};
space_idx = {1:3;   7:9;   [1:3, 7:9];      13:15; [1:3, 13:15]; [7:9, 13:15];   [1:3, 7:9, 13:15]};
last_update_iter = 1; 
last_Gb_Fit = Gb_Fit;

% ----- Stage C variables -----
pos_min_xy = lb(1); pos_max_xy = ub(1);
pos_min_z  = lb(3); pos_max_z  = ub(3);
Bt_min = lb(19); Bt_max = ub(19);
lb16 = [repmat([pos_min_xy, pos_min_xy, pos_min_z, 0, 0], 1, 3), Bt_min];
ub16 = [repmat([pos_max_xy, pos_max_xy, pos_max_z, pi, 2*pi], 1, 3), Bt_max];
domain_span16 = ub16 - lb16;
dim16 = 16;
tail_ind16 = []; 
tail_started = false;
aops_min_step16 = domain_span16 * 1e-8;

% Adaptive parameters
shrink_factor16 = 0.5;
expand_rate = 1.5;

for t_iter = 1:Max_iter 
    r2 = rand;
    
    % ---------- Stage A: global exploration (CPO-adapted search + CDDE) ----------
    for i = 1:pop_num  
        U1 = rand(1, dim) > rand;
        if rand < rand  
            if rand < rand  
                y = (X(i, :) + X(randi(pop_num), :)) / 2;
                X(i, :) = X(i, :) + (randn) .* abs(2 * rand * Gb_Sol - y);
            else  
                y = (X(i, :) + X(randi(pop_num), :)) / 2;
                X(i, :) = (U1) .* X(i, :) + (1 - U1) .* (y + rand * (X(randi(pop_num), :) - X(randi(pop_num), :)));
            end
        else  
            Yt = 2 * rand * (1 - t_iter / Max_iter) ^ (t_iter / Max_iter);
            U2 = rand(1, dim) < 0.5; S = rand * U2;
            if rand < Tf  
                St = exp(fitness(i) / (sum(fitness) + eps)); S = S .* Yt .* St;
                X(i, :) = (1 - U1) .* X(i, :) + U1 .* (X(randi(pop_num), :) + St * (X(randi(pop_num), :) - X(randi(pop_num), :)) - S);
            else  
                Mt = exp(fitness(i) / (sum(fitness) + eps)); vt = X(i, :); Vtp = X(randi(pop_num), :);
                Ft = rand(1, dim) .* (Mt * (-vt + Vtp)); S = S .* Yt .* Ft;
                X(i, :) = (Gb_Sol + (alpha * (1 - r2) + r2) * (U2 .* Gb_Sol - X(i, :))) - S;
            end
            if local_strategy_idx ~= 0
                X(i, :) = mutations(X(i, :), X, Gb_Sol, lb, ub, dim, t_iter, Max_iter, local_strategy_idx);
            end
        end
        for j = 1:dim
            if X(i, j) > ub(j) || X(i, j) < lb(j)
                X(i, j) = lb(j) + rand * (ub(j) - lb(j));
            end
        end  
        nF = fobj(X(i, :));
        if fitness(i) < nF
            X(i, :) = Xp(i, :);
        else
            Xp(i, :) = X(i, :); 
            fitness(i) = nF;
            if fitness(i) <= Gb_Fit
                Gb_Sol = X(i, :); 
                Gb_Fit = fitness(i); 
            end
        end
    end
    
    % ---------- Stage B: CRPE ----------
    s2_improved = false; rescue_success = false; 
    if mod(t_iter, 3) == 0
        num_elite = max(2, round(0.2 * pop_num));
        [sorted_fit, sorted_idx] = sort(fitness);
        X_elite = X(sorted_idx(1:num_elite), :); 
        f_norm = (sorted_fit(1:num_elite) - min(sorted_fit)) / (max(sorted_fit) - min(sorted_fit) + eps);
        weights = exp(-5 * f_norm); weights = weights / sum(weights);
        X_centroid = Gb_Sol; 
        X_centroid(spatial_bt_dims) = sum(X_elite(:, spatial_bt_dims) .* weights', 1);
        beta_lens = (1 - t_iter / Max_iter)^3; 
        X_refract = Gb_Sol; 
        X_refract(spatial_bt_dims) = X_centroid(spatial_bt_dims) + beta_lens .* (X_centroid(spatial_bt_dims) - Gb_Sol(spatial_bt_dims));
        X_refract = min(max(X_refract, lb), ub); 
        f_refract = fobj(X_refract);
        if f_refract < Gb_Fit, Gb_Fit = f_refract; Gb_Sol = X_refract; s2_improved = true; end
    end
    
    if Gb_Fit < last_Gb_Fit
        last_update_iter = t_iter; last_Gb_Fit = Gb_Fit;
    end
    
    safe_threshold = 1e-3; 
    if t_iter > 0.1 * Max_iter && t_iter <= s2_limit && Gb_Fit > safe_threshold
        if (t_iter - last_update_iter) > 10 
            num_e = max(2, round(0.2 * pop_num));
            [~, s_fit_idx] = sort(fitness);
            elite_pool = X(s_fit_idx(1:num_e), :);
            for idx = 1:7 
                temp_sol = Gb_Sol; s_idx = space_idx{idx}; 
                cand1 = temp_sol; cand1(flip_idx{idx}) = -cand1(flip_idx{idx}); cand1(s_idx) = lb(s_idx) + ub(s_idx) - cand1(s_idx); 
                cand2 = temp_sol; cand2(flip_idx{idx}) = -cand2(flip_idx{idx});
                r1 = randi(num_e); r2 = randi(num_e); cand2(s_idx) = cand2(s_idx) + 0.5 * (elite_pool(r1, s_idx) - elite_pool(r2, s_idx));
                candidates = {cand1, cand2};
                for c = 1:2
                    cand = min(max(candidates{c}, lb), ub); f_res = fobj(cand);
                    if f_res < Gb_Fit
                        Gb_Fit = f_res; Gb_Sol = cand; last_update_iter = t_iter; last_Gb_Fit = Gb_Fit;
                        rescue_success = true; break; 
                    end
                end
                if rescue_success, break; end 
            end
            if ~rescue_success, last_update_iter = t_iter + 15; end
        end
    end
    
    if rescue_success || s2_improved
        [~, worst_idx] = max(fitness); 
        X(worst_idx, :) = Gb_Sol; fitness(worst_idx) = Gb_Fit; Xp(worst_idx, :) = Gb_Sol; 
    end
    
    % =====================================================================
    % Stage C: HB-SMOR (AMBS: block-separated spherical-manifold refinement, diversity-aware)
    % =====================================================================
    if t_iter > macro_limit  
        Gb_Sol16 = convert_19_to_16(Gb_Sol);
        f_Gb16 = Gb_Fit; 
        
        pos_dims16 = [1:3, 6:8, 11:13];
        ang_dims16 = [4:5, 9:10, 14:15];
        
        if ~tail_started
            tail_ind16 = Gb_Sol16;
            f_tail = f_Gb16;
            tail_started = true;
            
            % --- Adaptive step elasticity based on population diversity ---
            % Computed once here; negligible runtime cost.
            current_std19 = std(X, 0, 1);
            pop_diversity = mean(current_std19 ./ (domain_span + eps));
            
            % Adaptive factor 1: failure shrink factor 
            shrink_factor16 = 0.7 + 0.27 * min(1, pop_diversity / 0.1);%0.5  0.47
            
            % Adaptive factor 2: success expansion factor
            expand_rate = 1.3 - 0.5 * min(1, pop_diversity / 0.1);%1.5  0.5
            
            % Adaptive factor 3: initial angular step
            ang_base = 0.1 + 0.1 * min(1, pop_diversity / 0.1);%0.1  0.2
            
            X16 = zeros(pop_num, dim16);
            for i = 1:pop_num
                X16(i,:) = convert_19_to_16(X(i,:));
            end
            current_std16 = std(X16, 0, 1);
            
            aops_step = zeros(1, 16);
            aops_step(pos_dims16) = current_std16(pos_dims16) + domain_span16(pos_dims16) * 1e-4;
            aops_step(16) = current_std16(16) + domain_span16(16) * 1e-4;
            aops_step(ang_dims16) = ang_base; % apply diversity-aware angular step
        else
            if Gb_Fit < f_tail
                tail_ind16 = Gb_Sol16;
                f_tail = Gb_Fit;
            end
        end
        
        curr_ind16 = tail_ind16;
        
        % Physically separated block search
        blocks16 = {1:5, 6:10, 11:15, 16};
        
        for b = 1:length(blocks16)
            blk = blocks16{b};
            base_blk_ind = curr_ind16; 
            f_blk_base = f_tail;
            
            % --- Within-block orthogonal trial ---
            for d = blk
                if aops_step(d) < aops_min_step16(d), continue; end
                
                % Forward direction
                test_val = min(curr_ind16(d) + aops_step(d), ub16(d));
                temp_ind16 = curr_ind16; temp_ind16(d) = test_val;
                f_test = fobj(convert_16_to_19(temp_ind16));
                
                if f_test < f_tail
                    curr_ind16 = temp_ind16; f_tail = f_test;
                else
                    % Backward direction
                    test_val = max(curr_ind16(d) - aops_step(d), lb16(d));
                    temp_ind16 = curr_ind16; temp_ind16(d) = test_val;
                    f_test = fobj(convert_16_to_19(temp_ind16));
                    
                    if f_test < f_tail
                        curr_ind16 = temp_ind16; f_tail = f_test;
                    else
                        aops_step(d) = aops_step(d) * shrink_factor16; % apply adaptive shrink penalty
                    end
                end
            end
            
            % --- Standard pattern extrapolation within block ---
            if f_tail < f_blk_base 
                pattern16 = curr_ind16 - base_blk_ind; 
                extrap_ind16 = curr_ind16;
                
                for d = blk
                    extrap_ind16(d) = extrap_ind16(d) + 1.2 * pattern16(d);
                end
                
                extrap_ind16 = min(max(extrap_ind16, lb16), ub16); 
                f_extrap = fobj(convert_16_to_19(extrap_ind16));
                
                if f_extrap < f_tail
                    curr_ind16 = extrap_ind16; f_tail = f_extrap;
                    success_mask = (pattern16 ~= 0);
                    for d = blk
                        if success_mask(d)
                            aops_step(d) = min(aops_step(d) * expand_rate, domain_span16(d) * 0.1); % apply adaptive expansion factor
                        end
                    end
                end
            end
        end
        
        tail_ind16 = curr_ind16;
        if f_tail < Gb_Fit
            Gb_Fit = f_tail;
            Gb_Sol = convert_16_to_19(tail_ind16);
        end
    end
    
    Conv_curve(t_iter) = Gb_Fit; 
end
fMin = Gb_Fit; bestX = Gb_Sol; curve = Conv_curve; t = etime(clock, t_start);  
end

% ==================== 19-D <-> 16-D parameter conversion ====================
function x16 = convert_19_to_16(x19)
    x16 = zeros(1,16);
    for k = 0:2
        base19 = k*6; base16 = k*5;
        x16(base16+1:base16+3) = x19(base19+1:base19+3);
        m = x19(base19+4); n = x19(base19+5); p = x19(base19+6);
        norm_mag = sqrt(m^2 + n^2 + p^2);
        if norm_mag < 1e-12
            theta = 0; phi = 0;
        else
            m = m/norm_mag; n = n/norm_mag; p = p/norm_mag;
            theta = acos(max(-1, min(1, p)));        
            phi = atan2(n, m);                        
            if phi < 0, phi = phi + 2*pi; end
        end
        x16(base16+4) = theta; x16(base16+5) = phi;
    end
    x16(16) = x19(19);  
end

function x19 = convert_16_to_19(x16)
    x19 = zeros(1,19);
    for k = 0:2
        base16 = k*5; base19 = k*6;
        x19(base19+1:base19+3) = x16(base16+1:base16+3);
        theta = x16(base16+4); phi = x16(base16+5);
        x19(base19+4) = sin(theta)*cos(phi);
        x19(base19+5) = sin(theta)*sin(phi);
        x19(base19+6) = cos(theta);
    end
    x19(19) = x16(16);
end

% ==================== Helper functions ====================
function Positions = initialization(SearchAgents_no, dim, ub, lb)
    Boundary_no = size(ub, 2); 
    if Boundary_no == 1
        Positions = rand(SearchAgents_no, dim) .* (ub - lb) + lb;
    else
        Positions = zeros(SearchAgents_no, dim); 
        for i = 1:dim
            Positions(:, i) = rand(SearchAgents_no, 1) .* (ub(i) - lb(i)) + lb(i);
        end
    end
end

function mx = mutations(x, x_all, xbest, lb, ub, dim, iter, max_iter, strategy_idx)
    mx = x;
    if strategy_idx == 25
        if rand < 0.7  
            r_idx = randperm(size(x_all, 1), 2); 
            F = 0.3 + 0.4 * tan(pi * (rand - 0.5));   
            if abs(F) > 1, F = 1; end 
            mx = x + F .* (xbest - x) + F .* (x_all(r_idx(1), :) - x_all(r_idx(2), :));
        end
        Flag4ub = mx > ub; Flag4lb = mx < lb;
        mx = (mx .* (~(Flag4ub + Flag4lb))) + ub .* Flag4ub + lb .* Flag4lb;
    end
end