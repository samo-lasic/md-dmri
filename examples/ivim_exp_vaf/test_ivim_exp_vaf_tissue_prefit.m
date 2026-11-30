function test_ivim_exp_vaf_tissue_prefit()
% Deterministic numerical and image tests for optional tissue pre-fitting.
% No claim is made that a tissue-only pre-fit is unbiased on IVIM data.

opt = ivim_exp_vaf_opt;
settings = opt.ivim_exp_vaf;
xps.n = 9;
xps.b = [10 50 100 200 10 50 100 200 10]' * 1e6;
xps.s_ind = [1 1 1 1 2 2 2 2 3]';
amplitudes = [1000 700 600];
d_tissue = 0.9e-9;
S = reshape(amplitudes(xps.s_ind), [], 1) .* exp(-xps.b * d_tissue);
ind = true(xps.n, 1);

% Two intercepts are used at high b; the low-b-only third group is absent.
for weighted = [0 1]
    settings.do_tissue_prefit_weighted = weighted;

    for fraction = [0 0.35 1]
        settings.tissue_bound_fraction = fraction;
        [e, lb, ub] = ivim_exp_vaf_1d_data2d_tissue(S, xps, settings, ind);
        assert(abs(e - d_tissue) < 1e-20, 'Exact tissue slope was not recovered.');
        assert(abs(lb - (e - (e - settings.fit_lb(5)) * fraction)) < 1e-22);
        assert(abs(ub - (e + (settings.fit_ub(5) - e) * fraction)) < 1e-22);
    end

    % Check the actual weighted/unweighted least-squares solution separately.
    noisy = S .* exp(0.02 * sin((1:xps.n)'));
    selected = xps.b >= settings.tissue_prefit_b_min;
    X = [double(xps.s_ind(selected) == 1), double(xps.s_ind(selected) == 2), ...
        -xps.b(selected) * 1e-9];
    y = log(noisy(selected));
    W = eye(nnz(selected));

    if weighted
        W = diag(noisy(selected).^2);
    end

    expected = (X' * W * X) \ (X' * W * y);
    actual = ivim_exp_vaf_1d_data2d_tissue(noisy, xps, settings, ind);
    assert(abs(actual - expected(end) * 1e-9) < 1e-19);

    for scale = [100 1000]
        scaled = ivim_exp_vaf_1d_data2d_tissue(scale * noisy, xps, settings, ind);
        assert(abs(scaled - actual) < 1e-20, 'Signal scaling changed the tissue estimate.');
    end
end

% Explicit failures: no fallback or clamping of the estimate.
settings = opt.ivim_exp_vaf;
invalid = settings;
invalid.tissue_prefit_b_min = 1e10;
local_expect_error(@() ivim_exp_vaf_1d_data2d_tissue(S, xps, invalid, ind), ...
    'ivim_exp_vaf:TissuePrefitEmpty');

invalid = settings;
invalid.tissue_prefit_b_min = 200e6; % one b per remaining series
local_expect_error(@() ivim_exp_vaf_1d_data2d_tissue(S, xps, invalid, ind), ...
    'ivim_exp_vaf:TissuePrefitRank');

invalid = settings;
invalid.tissue_bound_fraction = 1.1;
local_expect_error(@() ivim_exp_vaf_1d_data2d_tissue(S, xps, invalid, ind), ...
    'ivim_exp_vaf:TissuePrefitFraction');

bad_signal = S;
bad_signal(2) = 0;
local_expect_error(@() ivim_exp_vaf_1d_data2d_tissue(bad_signal, xps, settings, ind), ...
    'ivim_exp_vaf:TissuePrefitSignal');

outside = reshape(amplitudes(xps.s_ind), [], 1) .* exp(-xps.b * 4e-9);
local_expect_error(@() ivim_exp_vaf_1d_data2d_tissue(outside, xps, settings, ind), ...
    'ivim_exp_vaf:TissuePrefitOutsideBounds');

ind(2) = 0;
ivim_exp_vaf_1d_data2d_tissue(bad_signal, xps, settings, ind);
fprintf('PASS tissue regression, weighting, fractions, selection and explicit failures\n');

loaded = load(fullfile(fileparts(mfilename('fullpath')), 'data', 'full_xps.mat'), 'xps');
xps = loaded.xps;
xps.s_ind = 1 + mod((1:xps.n)', 2);
truth = [1100 0.9e-3 0.15 0.05 1.5e-9 1e-9 0.75];

for name = {'ivim_exp_vaf', 'ivim_exp_vaf_ballistic'}
    name = name{1};
    forward = str2func([name '_1d_fit2data']);
    fitter = str2func([name '_1d_data2fit']);
    signal = forward(truth, xps);
    base = feval([name '_opt']);
    base.(name).lsq_opts = optimoptions('lsqcurvefit', 'Display', 'off', ...
        'FunctionTolerance', 1e-12, 'StepTolerance', 1e-12, ...
        'OptimalityTolerance', 1e-12, 'MaxFunctionEvaluations', 10000);

    % Disabled subordinate settings must have no effect, including on RNG.
    for starts = [0 2]
        base.(name).n_inits = starts;
        rng(7413, 'twister');
        expected = fitter(signal, xps, base);
        expected_rng = rng;
        disabled = base;
        disabled.(name).tissue_prefit_b_min = Inf;
        disabled.(name).tissue_bound_fraction = -1;
        disabled.(name).do_tissue_prefit_weighted = 7;
        rng(7413, 'twister');
        actual = fitter(signal, xps, disabled);
        assert(isequal(actual, expected) && isequal(rng, expected_rng));
    end

    enabled = base;
    enabled.(name).do_tissue_prefit = 1;

    for starts = [0 2]
        enabled.(name).n_inits = starts;

        for fraction = [0 0.35 1]
            enabled.(name).tissue_bound_fraction = fraction;
            [e, lb, ub] = ivim_exp_vaf_1d_data2d_tissue(signal, xps, enabled.(name));
            rng(7413, 'twister');
            fitted = fitter(signal, xps, enabled);
            assert(all(isfinite(fitted)));
            assert(fitted(6) >= lb - 8 * eps(lb) && fitted(6) <= ub + 8 * eps(ub));

            if fraction == 0
                assert(abs(fitted(6) - e) <= 8 * eps(e));
            end
        end
    end

    % Caller-fixed Dt bypasses the pre-fit even when it would be unusable.
    enabled.(name).fit_guess(5) = truth(6);
    enabled.(name).fit_lb(5) = truth(6);
    enabled.(name).fit_ub(5) = truth(6);
    enabled.(name).tissue_prefit_b_min = Inf;
    fitted = fitter(signal, xps, enabled);
    assert(fitted(6) == truth(6));
    fprintf('PASS %s: disabled behavior/RNG, refined multistarts and fixed-Dt bypass\n', name);

    % Four voxels with different Dt: fixing to the pre-fit must be voxelwise.
    enabled = base;
    enabled.(name).do_tissue_prefit = 1;
    enabled.(name).tissue_bound_fraction = 0;
    enabled.(name).n_inits = 0;
    enabled.mio.do_parfor = 0;
    enabled.nii_ext = '.nii.gz';
    I = zeros(2, 2, 1, xps.n);
    estimates = zeros(2, 2);

    for k = 1:4
        [i, j] = ind2sub([2 2], k);
        voxel_truth = truth;
        voxel_truth(6) = (0.6 + 0.2 * k) * 1e-9;
        voxel_signal = forward(voxel_truth, xps);
        I(i, j, 1, :) = reshape(voxel_signal, 1, 1, 1, []);
        estimates(i, j) = ivim_exp_vaf_1d_data2d_tissue(voxel_signal, xps, enabled.(name));
    end

    output = fullfile(fileparts(mfilename('fullpath')), 'output', 'tissue_prefit', name);
    msf_mkdir(output);
    s.nii_fn = fullfile(output, 'synthetic.nii.gz');
    s.mask_fn = fullfile(output, 'mask.nii.gz');
    s.xps = xps;
    mdm_nii_write(I, s.nii_fn);
    mdm_nii_write(uint8(ones(2, 2)), s.mask_fn);
    mfs_fn = feval([name '_4d_data2fit'], s, fullfile(output, 'fit.mat'), enabled);
    mfs = mdm_mfs_load(mfs_fn);
    assert(max(abs(reshape(mfs.m(:, :, :, 6), 2, 2) - estimates), [], 'all') < 1e-20);
    files = feval([name '_4d_fit2param'], mfs_fn, output, enabled);
    map = mdm_nii_read(files{6});
    assert(max(abs(map(:) - estimates(:) * 1e9)) < 1e-10);
    assert(max(estimates(:)) - min(estimates(:)) > 0.1e-9);
    fprintf('PASS %s: independent per-voxel pre-fits and tissue-map export\n', name);
end
end

function local_expect_error(f, identifier)

try
    f();
catch exception
    assert(strcmp(exception.identifier, identifier), 'Unexpected error: %s', exception.message);
    return;
end

error('Expected error %s was not raised.', identifier);
end
