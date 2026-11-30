function mfs_fn = ivim_exp_vaf_4d_data2fit(s, o_fn, opt)
% Fit masked voxels in s.nii_fn using s.xps; save the model fit to o_fn.
% Optional s.mask_fn selects the voxels. Include b=0 in fitting.

if (nargin < 3)
    opt = struct;
end

opt = ivim_exp_vaf_opt(opt);
ivim_exp_vaf_check_xps(s.xps);
h = mdm_nii_read_header(s.nii_fn);

if h.dim(5) ~= s.xps.n
    error('ivim_exp_vaf:VolumeCountMismatch', ...
        'Image volume count must equal xps.n.');
end

xps = s.xps;
f = @(signal) ivim_exp_vaf_1d_data2fit(signal, xps, opt);
mfs_fn = mio_fit_model(f, s, o_fn, opt);
