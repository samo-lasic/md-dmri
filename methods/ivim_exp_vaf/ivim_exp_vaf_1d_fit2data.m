function s = ivim_exp_vaf_1d_fit2data(m, xps)
% Signal from the full IVIM model with monoexponential VAF.
%
% m = [s0, sigma_v, tau_c, f, d_blood, d_tissue, w(2:end)]

ivim_exp_vaf_check_xps(xps);

s0       = m(1);
sigma_v  = m(2);
tau_c    = m(3);
f        = m(4);
d_blood  = m(5);
d_tissue = m(6);
w        = [1, m(7:end)];

n_s = max(xps.s_ind(:));

if numel(w) ~= n_s
    error('ivim_exp_vaf_1d_fit2data:InvalidScaleWeights', ...
        'Expected %d scale weights from xps.s_ind, got %d.', n_s, numel(w));
end

b = xps.b(:);

% Retain the original lag quadrature: zero lag once, positive lags twice.
t = (0:size(xps.Rq, 2) - 1)' * xps.dt(1);
lag_weight = 2 * ones(size(t));
lag_weight(1) = 1;
kernel = lag_weight .* exp(-t ./ tau_c);
Q = (xps.Rq * kernel) .* xps.dt;

D = exp(-b .* d_tissue);
E_flow = exp(-0.5 * sigma_v^2 .* Q);
E = exp(-b .* d_blood) .* E_flow;

s_scale = s0 * w(:);
s = s_scale(xps.s_ind(:)) .* ((1 - f) .* D + f .* E);
end
