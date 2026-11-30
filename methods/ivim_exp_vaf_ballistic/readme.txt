Near-ballistic IVIM exponential-VAF approximation
================================================

Signal: s0*w(series)*[(1-fb)*exp(-b*Dt) +
                     fb*exp(-b*Db - sigma_v^2*(alpha2-K1/tau_c)/2)].

Options guess/bounds: [relative_s0, sigma_v, tau_c, fb, Dt].
Returned model: [s0, sigma_v, tau_c, fb, Db, Dt, w2, ...].
Physical terms use SI units in options and returned model vectors.
The reference series baseline is s0; other baselines are s0*w2, ... .
Equal bounds fix a parameter. Db is fixed in options. The approximation's
XPS-dependent tau lower bound does not establish its accuracy regime.

Optional tissue pre-fitting uses the shared helper
ivim_exp_vaf_1d_data2d_tissue in methods/ivim_exp_vaf (included by
setup_paths). See that method's readme for assumptions and failure modes.
Options in opt.ivim_exp_vaf_ballistic are:
  do_tissue_prefit = 0
  tissue_prefit_b_min = 50e6             (s/m^2, inclusive)
  do_tissue_prefit_weighted = 1          (log-linear weights S^2)
  tissue_bound_fraction = 0.35
The pre-fit sets the Dt guess and refines its bounds before random starts.
Fraction 0 fixes Dt to the estimate; 1 retains broad bounds. Already-fixed
Dt bypasses pre-fitting. Nonlinear residual weighting remains unchanged.
This is an experimental tissue-only estimate, not a new signal model.

The effective tau_c lower bound is the larger of fit_lb(3) and
max(K1/alpha2) over selected measurements with positive K1 and alpha2.
Excluded measurements do not affect this restriction. If this selected
set is empty, the configured lower bound is used without modification.
This prevents a negative approximate motion integral; it is not a
physiological or detectability limit. Estimates near this bound may be
limited by the approximation's domain, not by the data alone. Boundary
maps/flags are not currently exported. Fixed-tau validation is unchanged.

Required XPS: n, b, alpha2, K1, s_ind, with measurements stored in rows.
Series labels must be consecutive and start at 1. s_ind is a baseline
group, not intrinsically an FC/NC label. Do not powder-average encodings
with different alpha2 or K1 merely because they share a b-value.

4d_data2fit uses mio_fit_model; 4d_fit2param exports unclipped maps.
Map units: sigma_v mm/s, tau_c ms, diffusivities um^2/ms, fb as fraction,
s0 in original signal units, and dimensionless series ratios.

Initial 1D functions were copied from a waveform-development working tree
based on commit 7144f8c, including its uncommitted free-Dt updates. Forward
model is preserved; XPS validation is extended for framework compatibility,
and optional tissue pre-fitting was added locally. The integration example
is repository-contained.
