Near-ballistic IVIM image integration test
========================================

From the repository root, run setup_paths, then:
  demo_ivim_exp_vaf_ballistic_image
Add this example directory to the MATLAB path or run from this directory.
Compact checks of both fitters are in examples/ivim_exp_vaf/
test_ivim_exp_vaf_fitters.m.
Optional tissue pre-fitting is disabled in this demo. Its shared numerical
and voxelwise tests are test_ivim_exp_vaf_tissue_prefit.m in that directory.
See methods/ivim_exp_vaf/readme.txt for settings and assumptions.

This creates output/synthetic.nii.gz, its matching synthetic_xps.mat,
masks, fitted and known parameter maps, and a center-voxel fit PNG.
Open synthetic.nii.gz in MGUI. On slice 2, draw around one of the central
nine voxels, then select ivim_exp_vaf_ballistic. The 3-by-3 grid is embedded
at rows/columns 2:4 in a 5-by-5-by-3 volume; the remaining voxels are masked
background. This avoids MGUI's size-3 RGB heuristic. A multi-voxel ROI
mixes different model signals. The center voxel is (3,3,2).

Rows vary sigma_v [0.6 0.9 1.2] mm/s and Dt [0.7 1.0 1.3] um^2/ms.
Columns vary tau_c [100 150 200] ms and fraction [0.03 0.05 0.08].
The two series have distinct baselines (w2=0.75); raw signals are not
normalized before fitting. Blood diffusivity remains fixed at 1.5 um^2/ms.
All five base parameters and w2 are estimated in the primary image test.

The fixture uses idealized DDE encodings, not an acquired protocol. Data
are generated and fitted with the same approximation. Passing does not
validate its agreement with the full-Rq model or real-data identifiability.
Different timings may share the same b-value: the MGUI fit is therefore
displayed against acquisition number, not a single invented b-value curve.
Standard bt, b_delta, b_eta and u fields describe collinear x encoding.
Other methods may still fail compatibility checks: this is not a DTI or
DTD acquisition (one direction, one tensor shape, no TE variation).

The test also verifies map units, measurement selection/merging, masking,
and the MGUI plotting dispatcher. Generated output is ignored by Git.
