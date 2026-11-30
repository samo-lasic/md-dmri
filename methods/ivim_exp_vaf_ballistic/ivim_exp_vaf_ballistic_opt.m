function opt = ivim_exp_vaf_ballistic_opt(opt)
% Options for near-ballistic IVIM exponential-VAF fitting.

if nargin < 1
    opt = struct();
end

opt.ivim_exp_vaf_ballistic.present = 1;

if isfield(opt.ivim_exp_vaf_ballistic, 'd_tissue')
    error('ivim_exp_vaf_ballistic:ObsoleteTissueOption', 'Use entry 5 of fit_guess/fit_lb/fit_ub for D_tissue.');
end

opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'lsq_opts', ...
    optimoptions('lsqcurvefit', 'display', 'off'));
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'do_plot', 0);
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'n_inits', 0);

% Guess/bounds: [relative s0, sigma_v, tau_c, f, D_tissue], SI units.
% Equal bounds fix a parameter. D_blood remains fixed in options.
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'fit_guess', ...
    [1, 1.0e-3, 80e-3, 0.05, 0.8e-9]);
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'fit_lb', ...
    [0, 0.1e-3, 5e-3, 0.001, 0.1e-9]);
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'fit_ub', ...
    [2, 5.0e-3, 500e-3, 0.30, 3.0e-9]);

opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'd_blood', 1.5e-9);
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'scale_weight_lb', 0);
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'scale_weight_ub', 2);

% Optional per-voxel tissue pre-fit; already-fixed Dt is left unchanged.
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'do_tissue_prefit', 0);
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'tissue_prefit_b_min', 50e6); % b >= threshold, SI
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'do_tissue_prefit_weighted', 1); % log-linear weights proportional to S^2
opt.ivim_exp_vaf_ballistic = msf_ensure_field(opt.ivim_exp_vaf_ballistic, 'tissue_bound_fraction', 0.35); % 0: fix at estimate; 1: retain broad bounds
end
