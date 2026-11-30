function ivim_exp_vaf_check_xps(xps)
% Row-oriented Rq contract. Preserve the source common raster.

mdm_xps_check(xps);
required = {'b', 'dt', 'Rq', 's_ind'};

for c = 1:numel(required)
    if ~isfield(xps, required{c})
        error('ivim_exp_vaf:MissingXpsField', 'xps.%s required.', required{c});
    end
end

if isfield(xps, 't')
    error('ivim_exp_vaf:StoredTimeAxis', ...
        'Lag times are reconstructed from dt; remove the legacy t field.');
end

if ~isequal(size(xps.dt), [xps.n 1]) || ...
        any(~isfinite(xps.dt)) || any(xps.dt <= 0)
    error('ivim_exp_vaf:InvalidDt', 'dt must be a positive finite n-by-1 vector.');
end

if any(xps.dt ~= xps.dt(1))
    error('ivim_exp_vaf:MixedDt', 'This implementation requires a common dt.');
end

if ~ismatrix(xps.Rq) || isempty(xps.Rq) || any(~isfinite(xps.Rq(:)))
    error('ivim_exp_vaf:InvalidRq', 'Rq must be a finite n-by-lags matrix.');
end

if ~isequal(size(xps.b), [xps.n 1]) || ...
        ~isequal(size(xps.s_ind), [xps.n 1])
    error('ivim_exp_vaf:InvalidVectors', 'b and s_ind must be n-by-1 vectors.');
end

if ~isequal(unique(xps.s_ind)', 1:max(xps.s_ind))
    error('ivim_exp_vaf:InvalidSeries', 'Series must be consecutive integers starting at 1.');
end
