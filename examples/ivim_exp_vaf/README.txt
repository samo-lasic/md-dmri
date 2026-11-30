Full exponential/Rq image integration test
==========================================

Run setup_paths from the repository root, then enter this example folder
and run demo_ivim_exp_vaf_image. Outputs are ignored by Git.
Run test_ivim_exp_vaf_fitters for compact deterministic regression checks
of both fitters: free/fixed Dt, raw signal scaling, measurement selection
and separate baseline groups. No research overrides are required.
Run test_ivim_exp_vaf_tissue_prefit for the optional tissue pre-fit checks:
weighted/unweighted regression, bound fractions, disabled behavior/RNG,
selection, explicit failures and independent voxel estimates/map export.
The image demo keeps pre-fitting disabled. To experiment, set the method's
do_tissue_prefit=1; see methods/ivim_exp_vaf/readme.txt for its settings.
The tests verify implementation, not the scientific accuracy of this
tissue-only approximation on acquired IVIM data.

data/full_xps.mat is a copy derived from the existing selected-protocol XPS
15_rosenqvist_se_bipolar_constraint_matched_xps.mat: eight bipolar waveform
shapes, 9000 lag samples, dt=20 us. Each correlation is amplitude-scaled to
b=[0 50 150 300 500] s/mm^2. Correlation shape, raster and zero padding are
preserved. Rq is stored in measurement rows; lag times are not duplicated.
The original single baseline group is retained. This is a synthetic test,
not a recommendation to acquire the expanded protocol.

Nine conditions occupy rows/columns 2:4 of slice 2 in a 5-by-5-by-3 volume:
rows: sigma_v=[0.6 0.9 1.2] mm/s, Dt=[0.7 1.0 1.3] um^2/ms;
columns: tau_c=[100 150 200] ms, fb=[0.03 0.05 0.08].
The image is noiseless, uses raw signal intensities and fits Dt jointly.

For manual inspection, open output/synthetic.nii.gz in MGUI, select slice
2, draw a single-voxel ROI and choose ivim_exp_vaf. The center voxel
(3,3,2) has sigma_v=0.9 mm/s, tau_c=150 ms, fb=5%, Dt=1 um^2/ms.
Other methods may report incompatible acquisition requirements.

The demo tests image fitting, masking, map units, XPS subsampling/merging,
explicit zero padding and the plotting dispatcher. It does not establish
real-data accuracy, noise robustness or acquisition identifiability.
