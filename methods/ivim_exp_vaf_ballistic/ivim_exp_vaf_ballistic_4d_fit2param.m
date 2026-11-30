function fn = ivim_exp_vaf_ballistic_4d_fit2param(mfs_fn, o_path, opt)
% Export model maps without clipping fitted values.
% Units: s0 signal units; sigma_v mm/s; tau_c ms; fb fraction;
% d_blood and d_tissue um^2/ms; w2, w3, ... dimensionless baseline ratios.

if (nargin < 3)
    opt = struct;
end

opt = mdm_opt(opt);
mfs = mdm_mfs_load(mfs_fn);
names = {'s0', 'sigma_v', 'tau_c', 'fb', 'd_blood', 'd_tissue'};
scales = [1 1e3 1e3 1 1e9 1e9];
n_param = size(mfs.m, 4);

if n_param < 6
    error('ivim_exp_vaf_ballistic:InvalidModelFit', ...
        'Model fit must contain at least six parameters.');
end

for c = 7:n_param
    names{c} = sprintf('w%d', c - 5);
    scales(c) = 1;
end

msf_mkdir(o_path);
fn = cell(1, n_param);

for c = 1:n_param
    fn{c} = fullfile(o_path, ['ivim_exp_vaf_ballistic_' names{c} opt.nii_ext]);
    mdm_nii_write(mfs.m(:, :, :, c) * scales(c), fn{c}, mfs.nii_h);
end
