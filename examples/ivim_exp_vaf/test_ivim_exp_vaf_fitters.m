function test_ivim_exp_vaf_fitters()
% Compact deterministic checks for both fitters; run setup_paths first.
% Each model generates its own noiseless data. This is not a comparison of
% approximation accuracy. Uses the same stored XPS as the full image demo.

loaded = load(fullfile(fileparts(mfilename('fullpath')), 'data', 'full_xps.mat'), 'xps');
xps = loaded.xps;
truth = [1100 0.9e-3 0.15 0.05 1.5e-9 1e-9];
models = {'ivim_exp_vaf', 'ivim_exp_vaf_ballistic'};

for c = 1:numel(models)
    name = models{c};
    forward = str2func([name '_1d_fit2data']);
    fitter = str2func([name '_1d_data2fit']);
    opt = feval([name '_opt']);
    opt.(name).lsq_opts = optimoptions('lsqcurvefit', 'Display', 'off', ...
        'FunctionTolerance', 1e-12, 'StepTolerance', 1e-12, ...
        'OptimalityTolerance', 1e-12, 'MaxFunctionEvaluations', 10000);
    signal = forward(truth, xps);

    % Relative s0 options: physical parameters must not change with amplitude.
    for scale = [1 100 1000]
        fitted = fitter(scale * signal, xps, opt);
        fitted(1) = fitted(1) / scale;
        assert(max(abs((fitted - truth) ./ truth)) < 1e-3, ...
            '%s failed free-Dt recovery/amplitude scaling.', name);
    end

    % Equal bounds remove Dt from optimization, while retaining its m entry.
    fixed_opt = opt;
    fixed_opt.(name).fit_guess(5) = truth(6);
    fixed_opt.(name).fit_lb(5) = truth(6);
    fixed_opt.(name).fit_ub(5) = truth(6);
    fitted = fitter(signal, xps, fixed_opt);
    assert(fitted(6) == truth(6), '%s did not preserve fixed Dt.', name);
    assert(max(abs((fitted - truth) ./ truth)) < 1e-3);

    % Excluded signal values must not enter the residual or amplitude scale.
    ind = mod((1:xps.n)', 4) ~= 0;
    selected = signal;
    selected(~ind) = NaN;
    fitted = fitter(selected, xps, opt, ind);
    assert(max(abs((fitted - truth) ./ truth)) < 1e-3, ...
        '%s failed measurement selection.', name);

    if strcmp(name, 'ivim_exp_vaf_ballistic')
        % An excluded encoding must not change the effective tau bound.
        altered = xps;
        excluded = find(~ind & xps.alpha2 > 0 & xps.b > 0, 1);
        assert(~isempty(excluded), 'Fixture must include an excluded NC encoding.');
        altered.K1(excluded) = altered.alpha2(excluded) * 2 * opt.(name).fit_ub(3);
        altered_fit = fitter(selected, altered, opt, ind);
        assert(max(abs((altered_fit - fitted) ./ truth)) < 1e-6, ...
            'An excluded encoding changed the approximation fit bounds.');
        fprintf('PASS approximation tau bound ignores excluded encodings\n');
    end

    % Baseline groups are distinct from FC/NC classification.
    groups = xps;
    groups.s_ind = 1 + mod((1:xps.n)', 2);
    group_truth = [truth 0.75];
    signal = forward(group_truth, groups);
    fitted = fitter(signal, groups, opt);
    assert(max(abs((fitted - group_truth) ./ group_truth)) < 1e-3, ...
        '%s failed series baseline recovery.', name);

    % With all parameters fixed, no optimizer is needed.
    fixed_opt.(name).fit_guess = [truth(1) / max(signal), truth(2:4), truth(6)];
    fixed_opt.(name).fit_lb = fixed_opt.(name).fit_guess;
    fixed_opt.(name).fit_ub = fixed_opt.(name).fit_guess;
    fixed_opt.(name).scale_weight_lb = group_truth(7);
    fixed_opt.(name).scale_weight_ub = group_truth(7);
    fitted = fitter(signal, groups, fixed_opt);
    assert(max(abs((fitted - group_truth) ./ group_truth)) < 1e-12);
    fprintf('PASS %s: free/fixed Dt, amplitude scaling, selection, series and fixed parameters\n', name);
end
end
