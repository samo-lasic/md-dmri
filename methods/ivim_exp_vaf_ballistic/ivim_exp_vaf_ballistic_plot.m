function m = ivim_exp_vaf_ballistic_plot(S, xps, h, h2, opt)
% Fit an ROI mean signal once. Plot actual encodings by acquisition number:
% b alone does not distinguish the different waveform timings.

if (nargin < 5)
    opt = struct;
end

if (nargin < 4)
    h2 = [];
end

opt = ivim_exp_vaf_ballistic_opt(opt);
m = ivim_exp_vaf_ballistic_1d_data2fit(S, xps, opt);
prediction = ivim_exp_vaf_ballistic_1d_fit2data(m, xps);
weights = [1 m(7:end)];
baseline = m(1) * weights(xps.s_ind(:));
data = S(:) ./ baseline(:);
fit = prediction(:) ./ baseline(:);
n_series = max(xps.s_ind);

% Fixed identities across datasets. Shapes supplement color discrimination.
palette = [0 0 0; 1 0 0; 0.90 0.62 0; 0 0.62 0.45; ...
    0.60 0.40 0.70; 0.34 0.71 0.91; 0 0 1; ...
    0.80 0.47 0.65; 0.55 0.34 0.29; 0.50 0.50 0.50];
markers = {'o', '^', 's', 'd', 'v', 'o', '^', 's', 'd', 'v'};
cla(h);
hold(h, 'on');

for c = 1:n_series
    ind = find(xps.s_ind == c);
    style = 1 + mod(c - 1, size(palette, 1));
    color = palette(style, :);
    plot(h, ind, data(ind), markers{style}, 'Color', color, ...
        'MarkerFaceColor', color, 'MarkerSize', 4, ...
        'DisplayName', sprintf('Series %d', c));
    plot(h, ind, fit(ind), '-', 'Color', color, ...
        'LineWidth', 1.5, 'HandleVisibility', 'off');
end

axis(h, 'on');
box(h, 'off');
signal_limits = [min([data; fit]), max([data; fit])];
signal_span = diff(signal_limits);
ylim(h, signal_limits + [-0.05 0.30] * signal_span);
xlabel(h, 'Acquisition number', 'Interpreter', 'tex');
ylabel(h, 'Normalized signal', 'Interpreter', 'tex');
title(h, sprintf(['\\sigma_v=%.2f mm/s, \\tau_c=%.1f ms, ' ...
    'f_b=%.2f%%, D_t=%.2f \\mum^2/ms'], ...
    m(2) * 1e3, m(3) * 1e3, m(4) * 100, m(6) * 1e9), ...
    'Interpreter', 'tex', 'FontWeight', 'normal', 'FontSize', 10);
legend(h, 'show', 'Location', 'northeast', 'Box', 'off', 'Interpreter', 'tex');

if ~isempty(h2)
    cla(h2);
    plot(h2, 1:xps.n, data - fit, 'k.');
    axis(h2, 'on');
    box(h2, 'off');
    xlabel(h2, 'Acquisition number', 'Interpreter', 'tex');
    ylabel(h2, 'Normalized residual', 'Interpreter', 'tex');
    title(h2, sprintf('Signal RMSE = %.4g', ...
        sqrt(mean((S(:) - prediction(:)).^2))), 'Interpreter', 'tex');
end
