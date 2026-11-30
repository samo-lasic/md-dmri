function xps = ivim_exp_vaf_convert_xps(legacy)
% Explicit conversion of the legacy Rq layout. No resampling or truncation.

if ~isscalar(legacy.dt) || ~isfinite(legacy.dt) || legacy.dt <= 0
    error('ivim_exp_vaf:InvalidLegacyDt', 'Legacy dt must be a positive scalar.');
end

n_lags = numel(legacy.t);
expected_t = (0:n_lags - 1)' * legacy.dt;

if ~isequal(size(legacy.t), [n_lags 1]) || ...
        any(~isfinite(legacy.t)) || ...
        any(abs(legacy.t - expected_t) > 16 * eps(max(expected_t) + legacy.dt))
    error('ivim_exp_vaf:InvalidLegacyTime', 'Expected uniform zero-origin lag times.');
end

if ~isequal(size(legacy.Rq), [n_lags legacy.n])
    error('ivim_exp_vaf:InvalidLegacyRq', 'Expected lag-by-measurement Rq.');
end

xps = rmfield(legacy, 't');
xps.Rq = legacy.Rq.';
xps.dt = repmat(legacy.dt, legacy.n, 1);
ivim_exp_vaf_check_xps(xps);
