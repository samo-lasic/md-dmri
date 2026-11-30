function [d_tissue, lower, upper] = ivim_exp_vaf_1d_data2d_tissue(signal, xps, opt, ind)
% Common tissue pre-fit for the full and near-ballistic models.
% opt is the selected method's settings (opt.ivim_exp_vaf or
% opt.ivim_exp_vaf_ballistic), not the outer options structure.
% Fit log(S)=intercept(series)-b*Dt, assuming negligible vascular signal.
% Return the estimate and refined bounds in m^2/s. No input is modified.

if nargin < 4
    ind = ~isnan(signal);
end

if ~isscalar(opt.tissue_prefit_b_min) || ...
        ~isfinite(opt.tissue_prefit_b_min) || opt.tissue_prefit_b_min < 0
    error('ivim_exp_vaf:TissuePrefitThreshold', 'tissue_prefit_b_min must be finite and nonnegative.');
end

fraction = opt.tissue_bound_fraction;

if ~isscalar(fraction) || ~isfinite(fraction) || fraction < 0 || fraction > 1
    error('ivim_exp_vaf:TissuePrefitFraction', 'tissue_bound_fraction must be between 0 and 1.');
end

if ~isscalar(opt.do_tissue_prefit_weighted) || ...
        ~ismember(opt.do_tissue_prefit_weighted, [0 1])
    error('ivim_exp_vaf:TissuePrefitWeighting', 'do_tissue_prefit_weighted must be 0 or 1.');
end

if numel(signal) ~= xps.n || numel(ind) ~= xps.n
    error('ivim_exp_vaf:TissuePrefitSize', 'signal and ind must have xps.n elements.');
end

selected = ind(:) & xps.b(:) >= opt.tissue_prefit_b_min;
S = signal(selected);
S = S(:);

if isempty(S)
    error('ivim_exp_vaf:TissuePrefitEmpty', 'No selected measurements meet the tissue pre-fit b threshold.');
end

if ~isreal(S) || any(~isfinite(S)) || any(S <= 0)
    error('ivim_exp_vaf:TissuePrefitSignal', 'Selected tissue pre-fit signals must be finite, real and positive.');
end

b = xps.b(selected);

if any(~isfinite(b))
    error('ivim_exp_vaf:TissuePrefitB', 'Selected tissue pre-fit b-values must be finite.');
end

% Each represented baseline group gets an intercept; all share one slope.
series = xps.s_ind(selected);
groups = unique(series);
intercepts = double(bsxfun(@eq, series(:), groups(:)'));

% Scale b as in DTI; the fitted slope is converted back to SI below.
X = [intercepts -b(:) * 1e-9];
y = log(S);

if opt.do_tissue_prefit_weighted
    % A common normalization does not change weights proportional to S^2.
    weights = S / max(S);
    X = bsxfun(@times, X, weights);
    y = y .* weights;
end

if rank(X) < size(X, 2)
    error('ivim_exp_vaf:TissuePrefitRank', ...
        'Selected high-b measurements cannot identify a common tissue slope with separate series intercepts.');
end

parameters = X \ y;
d_tissue = parameters(end) * 1e-9;

if ~isfinite(d_tissue) || d_tissue < opt.fit_lb(5) || d_tissue > opt.fit_ub(5)
    error('ivim_exp_vaf:TissuePrefitOutsideBounds', ...
        'Estimated tissue diffusivity %.9g is outside the original bounds [%.9g, %.9g] m^2/s.', ...
        d_tissue, opt.fit_lb(5), opt.fit_ub(5));
end

% Retain the specified fraction of the distance to each original bound.
lower = d_tissue - (d_tissue - opt.fit_lb(5)) * fraction;
upper = d_tissue + (opt.fit_ub(5) - d_tissue) * fraction;
