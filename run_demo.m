function summary = run_demo(mode, n_rep)
%RUN_DEMO  End-to-end check of the minimal MS-CPO package.
%
%   run_demo              runs all 40 measured configurations once each,
%                         scores every estimate, and prints a summary.
%   run_demo('all', k)    runs all 40 configurations k times each.
%   run_demo(k)           runs configuration 1 (label 100114) k times and
%                         reports the median elapsed time (timing mode).
%   run_demo('first', k)  same as run_demo(k).
%
%   The first run of configuration 1 is checked against the reference result.
%   The paper's random-state rule is applied before every algorithm call:
%   rng(rep); rng(rep*1000 + 1, 'twister').
%
% No toolbox is required.
%
% Note on timing: the first call in a fresh MATLAB session includes MATLAB's
% one-time parsing/compilation (JIT) cost and is slower than later calls.
% The stage-1 time reported in the paper for MS-CPO (about 0.18 s) is a
% median over 50 warmed repetitions on each of the 40 configurations,
% measured in a dedicated timing run with tic/toc around the algorithm call
% after discarding one warm-up repetition. It is not the time of a single
% cold call.

if nargin < 1 || isempty(mode)
    mode = 'all';
    n_rep = 5;
elseif isnumeric(mode)
    n_rep = mode;
    mode = 'first';
else
    mode = lower(char(mode));
    if nargin < 2 || isempty(n_rep)
        n_rep = 1;
    end
end
if ~any(strcmp(mode, {'all', 'first'}))
    error('run_demo:badMode', ...
        'Unknown mode "%s". Use run_demo, run_demo(''all'', n), or run_demo(n).', mode);
end
if ~isscalar(n_rep) || n_rep < 1 || n_rep ~= fix(n_rep)
    error('run_demo:badCount', 'Number of repetitions must be a positive integer.');
end

root_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(root_dir, 'src', 'core'));
P = mscpo_paths(); %#ok<NASGU>

prob = default_problem();
[labels, poses] = load_ground_truth();
n_cfg = numel(labels);

if strcmp(mode, 'all')
    ds_list = 1:n_cfg;
else
    ds_list = 1;
end

n_runs = numel(ds_list) * n_rep;
fMin_all = zeros(1, n_runs);
Ep_all = zeros(1, n_runs);
Eo_all = zeros(1, n_runs);
success_all = false(1, n_runs);
time_all = zeros(1, n_runs);
k = 0;
t_total = tic;

for ds = ds_list
    label = labels{ds};
    truth = reshape(poses(ds, :), 6, 3)';

    Bm = load_measurement(label);
    if ~isequal(size(Bm), [25 3]) || any(~isfinite(Bm(:)))
        error('run_demo:badMeasurement', 'Invalid measurement for label %s.', label);
    end
    fobj = build_objective(Bm, prob.sensor_pos);

    for rep = 1:n_rep
        % Same random-state rule used before each algorithm call in the paper.
        rng(rep);
        rng(rep * 1000 + 1, 'twister');
        [fMin, bestX, curve, elapsed] = MSCPO3( ...
            40, 450, prob.lb, prob.ub, prob.dim, fobj);
        m = score_solution(bestX, truth);

        k = k + 1;
        fMin_all(k) = fMin;
        Ep_all(k) = m.Ep_run;
        Eo_all(k) = m.Eo_run;
        success_all(k) = m.is_success;
        time_all(k) = elapsed;

        if strcmp(mode, 'all')
            fprintf('MS-CPO on configuration %d/%d (label %s), repetition %d:\n', ...
                ds, n_cfg, label, rep);
        else
            fprintf('MS-CPO on configuration 1 (label %s), repetition %d:\n', label, rep);
        end
        fprintf('  success = %d, fMin = %.9e, Ep = %.6f mm, Eo = %.6f deg, time = %.3f s\n', ...
            m.is_success, fMin, m.Ep_run, m.Eo_run, elapsed);

        if ds == 1 && rep == 1
            % Reference values for MATLAB R2024b. The tolerances catch accidental
            % protocol, data-loading, or objective changes without requiring
            % bitwise equality across MATLAB releases and hardware.
            assert(numel(curve) == 450, 'Unexpected convergence-curve length: %d', numel(curve));
            assert(m.is_success, 'Expected success on configuration 1, repetition 1.');
            assert(abs(fMin - 2.102390e-05) <= 1e-10, 'Unexpected fMin: %.12e', fMin);
            assert(abs(m.Ep_run - 2.1551) <= 1e-4, 'Unexpected Ep: %.8f mm', m.Ep_run);
            assert(abs(m.Eo_run - 1.4178) <= 1e-4, 'Unexpected Eo: %.8f deg', m.Eo_run);
            fprintf('Reference checks passed.\n');
        end
    end
end

total_elapsed = toc(t_total);

if strcmp(mode, 'all')
    n_ok = sum(success_all);
    fprintf('\n=== Summary: %d configurations, %d run(s) each ===\n', n_cfg, n_rep);
    fprintf('  configurations loaded: %d/%d\n', n_cfg, n_cfg);
    fprintf('  successful runs: %d/%d (%.1f%%)\n', n_ok, n_runs, 100 * n_ok / n_runs);
    if n_ok > 0
        fprintf('  mean Ep (successful runs): %.3f mm, mean Eo: %.3f deg\n', ...
            mean(Ep_all(success_all)), mean(Eo_all(success_all)));
    end
    fprintf('  total time: %.1f s (median per run: %.3f s)\n', ...
        total_elapsed, median(time_all));
end

if n_rep > 1
    fprintf('Median time over %d repetitions: %.3f s (first call includes warm-up)\n', ...
        n_rep, median(time_all));
end

if nargout > 0
    summary = struct('labels', {labels(ds_list)}, 'fMin', fMin_all, ...
        'Ep_mm', Ep_all, 'Eo_deg', Eo_all, 'success', success_all, ...
        'time_s', time_all);
end
end
