Full exponential-VAF imaging integration
========================================

These imaging functions use the same names as the separate research
implementation. Do not add both implementations to the MATLAB path.
The source fitting/options interface is preserved, including free/fixed Dt:
  options: [relative_s0, sigma_v, tau_c, fb, Dt]
  returned m: [s0, sigma_v, tau_c, fb, Db, Dt, w2, ...]
Physical parameters are SI; Db remains fixed in options.

Optional tissue pre-fit (also used by the near-ballistic fitter)
--------------------------------------------------------------
Settings in each method's options structure:
  do_tissue_prefit = 0
  tissue_prefit_b_min = 50e6             (s/m^2, inclusive threshold)
  do_tissue_prefit_weighted = 1
  tissue_bound_fraction = 0.35

When enabled, ivim_exp_vaf_1d_data2d_tissue fits log(S)=a(series)-b*Dt
independently for each voxel, using only included measurements above the
threshold. s_ind defines baseline groups, not waveform shapes. One common
slope and one intercept per represented group are fitted together. The
weighted regression uses weights proportional to S^2; nonlinear residual
weighting is unchanged. A tissue-only monoexponential signal is assumed:
residual blood signal or timing-dependent tissue diffusion can bias Dt.

For estimate e and original bounds lb, ub, the new bounds are
  e-(e-lb)*tissue_bound_fraction, e+(ub-e)*tissue_bound_fraction.
The initial guess becomes e. Random starts use the refined bounds.
Fraction 0 fixes Dt to e; 1 retains the original bounds but changes the
initial guess. Already-fixed Dt bypasses pre-fitting. Disabled pre-fitting
leaves the previous fit and random-number sequence unchanged.

Empty subsets, nonpositive/nonfinite selected signals, rank-deficient
regressions and estimates outside the original bounds raise errors.
There is no fallback or clipping. At least one represented series must
provide b-value variation; differences between series alone do not identify
the slope. Image fitting propagates these errors.

XPS: Rq is measurements-by-lags, dt is measurements-by-1. This implementation
requires a common positive dt. No stored t is used; lag times are derived
as (0:n_lags-1)*dt. Preserve the original zero-lag-once, positive-lags-twice
quadrature. No change to the signal equation is intended.

ivim_exp_vaf_convert_xps explicitly converts a legacy XPS copy:
validate its uniform zero-origin t, transpose Rq, expand dt, remove t.
Other fields are retained and must satisfy mdm_xps_check. No automatic
legacy-layout detection or changes to framework utilities are included.

For different correlation lengths, explicitly zero-pad to a common number
of lag columns before mdm_xps_merge. Mixed dt is rejected, not resampled.

The 1D source snapshot came from a working tree based on 7144f8c, including
its uncommitted free-Dt updates. Naming, XPS validation and correlation
layout/integration were adapted; optional tissue pre-fitting was added
locally afterward. Original source files remain untouched.
