function results = demo_ivim_exp_vaf_image()
% Isolated full exponential/Rq image integration test. Run setup_paths first.
% The XPS fixture is converted from existing collinear bipolar waveforms,
% scaled to five b-values, with the original correlation samples preserved.
% This is a noiseless software test, not protocol optimization/validation.

sigma_mm_s = [0.6 0.9 1.2];
tau_ms = [100 150 200];
fb = [0.03 0.05 0.08];
dtissue_um2_ms = [0.7 1.0 1.3];
example_dir = fileparts(mfilename('fullpath'));
output_dir = fullfile(example_dir, 'output');
msf_mkdir(output_dir);
timer = tic;
loaded = load(fullfile(example_dir, 'data', 'full_xps.mat'), 'xps');
xps = loaded.xps;
ivim_exp_vaf_check_xps(xps);

% Nine test voxels embedded in 3D, avoiding MGUI's size-3 RGB heuristic.
I = zeros(5, 5, 3, xps.n);
truth = zeros(5, 5, 3, 6);
mask = zeros(5, 5, 3, 'uint8');
mask(2:4, 2:4, 2) = 1;

for i = 1:3
    for j = 1:3
        m = [800 + 100 * i + 50 * j, sigma_mm_s(i) * 1e-3, tau_ms(j) * 1e-3, ...
            fb(j), 1.5e-9, dtissue_um2_ms(i) * 1e-9];
        truth(i + 1, j + 1, 2, :) = reshape(m, 1, 1, 1, []);
        I(i + 1, j + 1, 2, :) = reshape(ivim_exp_vaf_1d_fit2data(m, xps), 1, 1, 1, []);
    end
end

h = mdm_nii_h_empty;
s.nii_fn = fullfile(output_dir, 'synthetic.nii.gz');
s.mask_fn = fullfile(output_dir, 'synthetic_mask.nii.gz');
xps_fn = fullfile(output_dir, 'synthetic_xps.mat');
mdm_nii_write(I, s.nii_fn, h);
mdm_nii_write(mask, s.mask_fn, h);
mdm_xps_save(xps, xps_fn);
s.xps = mdm_xps_load(xps_fn);
assert(isequal(mdm_nii_read(s.nii_fn), I), 'NIfTI round-trip failed.');
assert(isequal(s.xps, xps), 'XPS round-trip failed.');
roi_state.roi.I = I;
assert(isequal(size(mgui_roi_empty(roi_state)), size(mask)));

opt = ivim_exp_vaf_opt;
opt.mio.do_parfor = 0; % nine active voxels: serial integration test
opt.nii_ext = '.nii.gz';
opt.ivim_exp_vaf.lsq_opts = optimoptions('lsqcurvefit', 'Display', 'off', ...
    'FunctionTolerance', 1e-12, 'StepTolerance', 1e-12, ...
    'OptimalityTolerance', 1e-12, 'MaxFunctionEvaluations', 10000);
mfs_fn = ivim_exp_vaf_4d_data2fit(s, fullfile(output_dir, 'synthetic_fit.mat'), opt);
mfs = mdm_mfs_load(mfs_fn);
active = repmat(mask > 0, 1, 1, 1, 6);
relative_error = zeros(size(truth));
relative_error(active) = abs((mfs.m(active) - truth(active)) ./ truth(active));
assert(max(relative_error(:)) < 0.01, 'Image recovery exceeded 1% tolerance.');
assert(all(mfs.m(~active) == 0), 'Background voxels were fitted.');

map_files = ivim_exp_vaf_4d_fit2param(mfs_fn, output_dir, opt);
scales = [1 1e3 1e3 1 1e9 1e9];
names = {'s0', 'sigma_v', 'tau_c', 'fb', 'd_blood', 'd_tissue'};
fprintf('Full-Rq 3-by-3 image: maximum relative parameter errors\n');

for c = 1:6
    expected = mfs.m(:, :, :, c) * scales(c);
    exported = mdm_nii_read(map_files{c});
    assert(max(abs(expected(:) - exported(:))) < 1e-10, 'Map units mismatch.');
    errors = relative_error(:, :, :, c);
    fprintf('  %-10s %.5g %%\n', names{c}, 100 * max(errors(:)));
    mdm_nii_write(truth(:, :, :, c) * scales(c), ...
        fullfile(output_dir, ['truth_' names{c} opt.nii_ext]), h);
end

% Standard measurement selection and merging preserve every Rq sample.
m = reshape(truth(3, 3, 2, :), 1, []);
prediction = ivim_exp_vaf_1d_fit2data(m, xps);
ind = (1:xps.n)' <= xps.n / 2;
first = mdm_xps_subsample(xps, ind);
last = mdm_xps_subsample(xps, ~ind);
last.s_ind(:) = 2; % unique identity required by mdm_xps_merge
merged = mdm_xps_merge({first, last});
m_merged = [m 1];
assert(isequal(ivim_exp_vaf_1d_fit2data(m, first), prediction(ind)));
assert(isequal(ivim_exp_vaf_1d_fit2data(m_merged, merged), prediction));

% A shorter autocorrelation is explicitly zero-padded before merging.
shorter = mdm_xps_subsample(xps, ~ind);
shorter.Rq(:, end - 9:end) = [];
short_prediction = ivim_exp_vaf_1d_fit2data(m, shorter);
shorter.Rq(:, end + 1:size(xps.Rq, 2)) = 0;
assert(max(abs(ivim_exp_vaf_1d_fit2data(m, shorter) - short_prediction)) < 1e-10);
shorter.s_ind(:) = 2;
mdm_xps_merge({first, shorter});

mask(3, 3, 2) = 0;
masked = s;
masked.mask_fn = fullfile(output_dir, 'synthetic_mask_exclude_center.nii.gz');
mdm_nii_write(mask, masked.mask_fn, h);
masked_fn = ivim_exp_vaf_4d_data2fit(masked, fullfile(output_dir, 'masked_fit.mat'), opt);
masked_fit = mdm_mfs_load(masked_fn);
assert(all(reshape(masked_fit.m(3, 3, 2, :), [], 1) == 0), 'Mask was ignored.');

fig = figure('Visible', 'off', 'Position', [100 100 650 650]);
h1 = subplot(2, 1, 1, 'Parent', fig);
h2 = subplot(2, 1, 2, 'Parent', fig);
signal = reshape(I(3, 3, 2, :), [], 1);
mgui_analysis_plot('ivim_exp_vaf', signal, xps, xps_fn, [h1 h2], 1, opt);
drawnow;
assert(contains(h1.Title.String, '\sigma_v='), 'MGUI method plot was not used.');
saveas(fig, fullfile(output_dir, 'synthetic_center_fit.png'));
close(fig);
fprintf('PASS full-model image, map units, mask, XPS operations and plotting.\n');
fprintf('Output: %s\nElapsed: %.2f s\n', output_dir, toc(timer));
results = struct('data', s, 'truth', truth, 'mfs_fn', mfs_fn, 'relative_error', relative_error);
end
