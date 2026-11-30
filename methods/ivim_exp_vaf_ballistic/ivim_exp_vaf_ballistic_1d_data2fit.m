function m = ivim_exp_vaf_ballistic_1d_data2fit(signal, xps, opt, ind)
% Fit [relative s0, sigma_v, tau_c, f, D_tissue] and series ratios.
% Return m = [s0, sigma_v, tau_c, f, D_blood, D_tissue, w2, ...].
% Equal bounds fix parameters; s0 is relative to max(signal(ind)).

if nargin < 3
    opt = struct();
end

if nargin < 4
    ind = ~isnan(signal);
end

ivim_exp_vaf_ballistic_check_xps(xps);
opt = ivim_exp_vaf_ballistic_opt(opt);
settings = opt.ivim_exp_vaf_ballistic;
signal = double(signal(:));
ind = logical(ind(:));

if numel(signal) ~= xps.n || numel(ind) ~= xps.n
    error('ivim_exp_vaf_ballistic:InvalidSignalLength', 'signal and ind must have xps.n elements.');
end

signal_max = max(signal(ind));

if isempty(signal_max) || ~isfinite(signal_max) || signal_max <= 0
    error('ivim_exp_vaf_ballistic:InvalidSignalScale', 'Selected signal maximum must be finite and positive.');
end

if ~isequal(size(settings.fit_guess), [1 5]) || ...
        ~isequal(size(settings.fit_lb), [1 5]) || ~isequal(size(settings.fit_ub), [1 5])
    error('ivim_exp_vaf_ballistic:InvalidParameterArrays', 'Guess and bounds must be 1-by-5: [s0, sigma_v, tau_c, f, D_tissue].');
end

if any(~isfinite([settings.fit_guess settings.fit_lb settings.fit_ub])) || ...
        any(settings.fit_lb > settings.fit_ub)
    error('ivim_exp_vaf_ballistic:InvalidBounds', 'Parameter arrays must be finite with lower bounds <= upper bounds.');
end

% Refine per-voxel Dt bounds before scaling and randomized initialization.
if settings.do_tissue_prefit && settings.fit_lb(5) < settings.fit_ub(5)
    [estimate, lower, upper] = ivim_exp_vaf_1d_data2d_tissue(signal, xps, settings, ind);
    settings.fit_guess(5) = estimate;
    settings.fit_lb(5) = lower;
    settings.fit_ub(5) = upper;
end

% The s0 option is relative; returned s0 retains the measured signal scale.
n_s = max(xps.s_ind(:));
unit_to_SI = [signal_max, 1e-3, 100e-3, 1, 1e-9, ones(1, n_s - 1)];
option_units = [1, unit_to_SI(2:end)];
fit_guess = [settings.fit_guess, ones(1, n_s - 1)];
fit_lb = [settings.fit_lb, settings.scale_weight_lb * ones(1, n_s - 1)];
fit_ub = [settings.fit_ub, settings.scale_weight_ub * ones(1, n_s - 1)];

if settings.scale_weight_lb == settings.scale_weight_ub
    fit_guess(6:end) = settings.scale_weight_lb;
end

% Restrict the approximation's domain using only fitted measurements.
valid_tau = ind & (xps.alpha2(:) > 0) & (xps.K1(:) > 0);

if any(valid_tau)
    tau_min = max(xps.K1(valid_tau) ./ xps.alpha2(valid_tau));

    if fit_lb(3) == fit_ub(3) && fit_lb(3) < tau_min
        error('ivim_exp_vaf_ballistic:InvalidFixedTau', 'Fixed tau_c violates the XPS-dependent lower bound.');
    end

    fit_lb(3) = max(fit_lb(3), tau_min);
end

if fit_lb(3) > fit_ub(3)
    error('ivim_exp_vaf_ballistic:InvalidTauBounds', 'No valid tau_c within the supplied bounds.');
end

t_guess = fit_guess ./ option_units;
t_lb = fit_lb ./ option_units;
t_ub = fit_ub ./ option_units;
free = t_lb < t_ub;

if any(t_lb > t_ub) || any(t_guess(~free) ~= t_lb(~free))
    error('ivim_exp_vaf_ballistic:InvalidFixedParameter', 'Fixed parameters require matching guess and bounds.');
end

    function m_local = t2m(t_free)
        t_full = t_lb;
        t_full(free) = t_free;
        p = t_full .* unit_to_SI;
        m_local = [p(1:4), settings.d_blood, p(5:end)];
    end

    function s = fit_fun(t_free, varargin)
        s_full = ivim_exp_vaf_ballistic_1d_fit2data(t2m(t_free), xps);
        s = s_full(ind);
    end

if ~any(free)
    t = [];
elseif settings.n_inits > 0
    best_cost = Inf;

    % Do not consume a new random draw for an appended fixed Dt.
    draw = true(size(t_lb));
    draw(5) = free(5);

    for i_start = 1:settings.n_inits
        initial = t_lb;
        initial(draw) = t_lb(draw) + rand(size(t_lb(draw))) .* (t_ub(draw) - t_lb(draw));
        trial = lsqcurvefit(@fit_fun, initial(free), [], signal(ind), ...
            t_lb(free), t_ub(free), settings.lsq_opts);
        cost = sum((signal(ind) - fit_fun(trial)).^2);

        if cost < best_cost
            t = trial;
            best_cost = cost;
        end
    end
else
    t = lsqcurvefit(@fit_fun, t_guess(free), [], signal(ind), ...
        t_lb(free), t_ub(free), settings.lsq_opts);
end

m = t2m(t);

if settings.do_plot
    prediction = ivim_exp_vaf_ballistic_1d_fit2data(m, xps);
    plot(1:xps.n, signal, '.', 1:xps.n, prediction, 'o');
    pause(0.05);
end
end
