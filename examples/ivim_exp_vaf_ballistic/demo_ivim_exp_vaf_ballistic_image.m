function results = demo_ivim_exp_vaf_ballistic_image()
% Test the near-ballistic model through real NIfTI I/O and image wrappers.
% Embeds a noiseless 3-by-3 grid in a 5-by-5-by-3 image, with XPS and mask.
% This is an implementation test using idealized DDE waveforms, not evidence
% of parameter identifiability or approximation accuracy for a real protocol.
% Run setup_paths from the repository first. Outputs stay beside this demo.
% Physiological points used in the existing waveform-development grid.

sigma_v_mm_s = [0.6 0.9 1.2];
tau_c_ms = [100 150 200];
fb = [0.03 0.05 0.08];
d_tissue_um2_ms = [0.7 1.0 1.3];
d_blood_um2_ms = 1.5;
w2 = 0.75;
relative_parameter_tolerance = 0.01; % maximum 1% error in every parameter
output_dir = fullfile(fileparts(mfilename('fullpath')), 'output');
timer = tic;
msf_mkdir(output_dir);

xps = local_make_xps();
mdm_xps_check(xps);
ivim_exp_vaf_ballistic_check_xps(xps);

% MGUI treats a first dimension of 3 as RGB. Pad the nine test voxels
% spatially, retaining a true 3D volume for all three ROI drawing views.
truth = zeros(5, 5, 3, 7);
I = zeros(5, 5, 3, xps.n);
mask = zeros(5, 5, 3, 'uint8');
mask(2:4, 2:4, 2) = 1;

for i = 1:3
    for j = 1:3
        m = [800 + 100 * i + 50 * j, sigma_v_mm_s(i) * 1e-3, ...
            tau_c_ms(j) * 1e-3, fb(j), d_blood_um2_ms * 1e-9, ...
            d_tissue_um2_ms(i) * 1e-9, w2];
        truth(i + 1, j + 1, 2, :) = reshape(m, 1, 1, 1, []);
        I(i + 1, j + 1, 2, :) = reshape(ivim_exp_vaf_ballistic_1d_fit2data(m, xps), 1, 1, 1, []);
    end
end

% Round-trip data and metadata through the same files used for real images.
h = mdm_nii_h_empty;
s.nii_fn = fullfile(output_dir, 'synthetic.nii.gz');
s.mask_fn = fullfile(output_dir, 'synthetic_mask.nii.gz');
xps_fn = fullfile(output_dir, 'synthetic_xps.mat');
mdm_nii_write(I, s.nii_fn, h);
mdm_nii_write(mask, s.mask_fn, h);
mdm_xps_save(xps, xps_fn);
s.xps = mdm_xps_load(xps_fn);
assert(isequal(mdm_nii_read(s.nii_fn), I), 'NIfTI signal round-trip failed.');
assert(isequal(s.xps, xps), 'XPS round-trip failed.');
roi_state.roi.I = I;
assert(isequal(size(mgui_roi_empty(roi_state)), size(mask)), ...
    'MGUI ROI allocation does not match the image spatial dimensions.');

% No waveform-development overrides or local path setup are used.
opt = ivim_exp_vaf_ballistic_opt;
opt.nii_ext = '.nii.gz';
opt.mio.do_parfor = 0; % nine voxels: intentionally serial integration test
opt.ivim_exp_vaf_ballistic.lsq_opts = optimoptions('lsqcurvefit', ...
    'Display', 'off', 'FunctionTolerance', 1e-12, 'StepTolerance', 1e-12, ...
    'OptimalityTolerance', 1e-12, 'MaxFunctionEvaluations', 10000);
mfs_fn = ivim_exp_vaf_ballistic_4d_data2fit(s, ...
    fullfile(output_dir, 'synthetic_fit.mat'), opt);
mfs = mdm_mfs_load(mfs_fn);
active_parameters = repmat(mask > 0, 1, 1, 1, 7);
relative_error = zeros(size(truth));
relative_error(active_parameters) = abs((mfs.m(active_parameters)- ...
    truth(active_parameters)) ./ truth(active_parameters));
assert(all(mfs.m(~active_parameters) == 0), 'Background voxels were fitted.');
assert(max(relative_error(:)) < relative_parameter_tolerance, ...
    'Image parameter recovery exceeded the declared tolerance.');

% Verify map filenames, units and agreement with the actual fitted values.
map_files = ivim_exp_vaf_ballistic_4d_fit2param(mfs_fn, output_dir, opt);
scales = [1 1e3 1e3 1 1e9 1e9 1];

for c = 1:7
    exported = mdm_nii_read(map_files{c});
    expected = mfs.m(:, :, :, c) * scales(c);
    assert(max(abs(exported(:) - expected(:))) < 1e-10, 'Map export mismatch.');
end

% Standard row-based XPS operations must preserve signal predictions.
subset = mod((1:xps.n)', 3) ~= 0;
reduced_xps = mdm_xps_subsample(xps, subset);
m = reshape(truth(3, 3, 2, :), 1, []);
prediction = ivim_exp_vaf_ballistic_1d_fit2data(m, xps);
assert(isequal(ivim_exp_vaf_ballistic_1d_fit2data(m, reduced_xps), ...
    prediction(subset)), 'XPS subsampling changed predictions.');
xps1 = mdm_xps_subsample(xps, xps.s_ind == 1);
xps2 = mdm_xps_subsample(xps, xps.s_ind == 2);
xps2.s_ind(:) = 2; % restore unique series identity before merging
merged_xps = mdm_xps_merge({xps1, xps2});
order = [find(xps.s_ind == 1); find(xps.s_ind == 2)];
assert(isequal(ivim_exp_vaf_ballistic_1d_fit2data(m, merged_xps), ...
    prediction(order)), 'XPS merging changed predictions.');

% A zero-mask voxel must remain unfitted.
mask(3, 3, 2) = 0;
masked = s;
masked.mask_fn = fullfile(output_dir, 'synthetic_mask_exclude_center.nii.gz');
mdm_nii_write(mask, masked.mask_fn, h);
masked_fn = ivim_exp_vaf_ballistic_4d_data2fit(masked, ...
    fullfile(output_dir, 'synthetic_masked_fit.mat'), opt);
masked_fit = mdm_mfs_load(masked_fn);
assert(all(reshape(masked_fit.m(3, 3, 2, :), [], 1) == 0), 'Mask was ignored.');

% Exercise the actual MGUI analysis dispatcher on a single synthetic voxel.
fig = figure('Visible', 'off', 'Position', [100 100 650 650]);
h1 = subplot(2, 1, 1, 'Parent', fig);
h2 = subplot(2, 1, 2, 'Parent', fig);
roi_signal = reshape(I(3, 3, 2, :), [], 1);
mgui_analysis_plot('ivim_exp_vaf_ballistic', roi_signal, xps, xps_fn, [h1 h2], 1, opt);
drawnow;
assert(contains(h1.Title.String, '\sigma_v='), 'MGUI method plot was not used.');
saveas(fig, fullfile(output_dir, 'synthetic_center_fit.png'));
close(fig);

% Save known maps for visual inspection next to fitted maps.
names = {'s0', 'sigma_v', 'tau_c', 'fb', 'd_blood', 'd_tissue', 'w2'};
fprintf('Noiseless 3-by-3 image test: maximum parameter errors\n');

for c = 1:7
    errors = relative_error(:, :, :, c);
    fprintf('  %-10s %.5g %%\n', names{c}, 100 * max(errors(:)));
    mdm_nii_write(truth(:, :, :, c) * scales(c), ...
        fullfile(output_dir, ['truth_' names{c} opt.nii_ext]), h);
end

fprintf('PASS: image fitting, map units, mask, XPS operations and MGUI route.\n');
fprintf('Output: %s\nElapsed: %.2f s\n', output_dir, toc(timer));
results = struct('data', s, 'truth', truth, 'mfs_fn', mfs_fn, ...
    'map_files', {map_files}, 'relative_error', relative_error);
end

function xps = local_make_xps()
% Deterministic ideal collinear DDE fixture, adapted from the source unit
% test generator. Only measurement-indexed ballistic fields are retained.
dt = 0.5e-3;
t = (0:dt:180e-3)';
delta = 8e-3;
separations = [50 60 85 100] * 1e-3;
b_values = [0 50 150 300 500] * 1e6;
n = 2 * numel(separations) * numel(b_values);
xps.n = n;
xps.b = zeros(n, 1);
xps.alpha2 = zeros(n, 1);
xps.K1 = zeros(n, 1);
xps.s_ind = zeros(n, 1);
c = 0;

for separation = separations
    starts = 90e-3 + [-1 1] * separation / 2 - delta;

    for second_sign = [-1 1]
        g = zeros(size(t));

        for block = 1:2
            polarity = 1;

            if block == 2
                polarity = second_sign;
            end

            first = t >= starts(block) & t < starts(block) + delta;
            second = t >= starts(block) + delta & t < starts(block) + 2 * delta;
            g(first) = g(first) + polarity;
            g(second) = g(second) - polarity;
        end

        q_base = cumsum(g) * dt;
        b_base = sum(q_base.^2) * dt;

        for b_target = b_values
            c = c + 1;
            q = q_base * sqrt(b_target / b_base);
            integral_q = cumtrapz(t, q);
            alpha = integral_q(end);
            xps.b(c) = sum(q.^2) * dt;
            xps.alpha2(c) = alpha^2;
            xps.K1(c) = 2 * trapz(t, integral_q .* (alpha - integral_q));
            xps.s_ind(c) = 1 + (second_sign == 1);
        end
    end
end

xps.bt = xps.b * [1 0 0 0 0 0]; % all ideal encoding waveforms lie along x
xps.b_delta = double(xps.b > 0);
xps.b_eta = zeros(n, 1);
xps.u = repmat([1 0 0], n, 1);
end
