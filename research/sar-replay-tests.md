# Test record for the SAR replay

Matt Warren · December 23, 2026 · [Public source revision](https://github.com/mfwarren/humanitys-homework-subsurface-radar/tree/17fa127c9a8049f170b5343480b60b84ceef7034)

The original working project ran 57 tests using local caches, previous outputs and site metadata. The transcript below preserves the outcome of that run. The identifiers for one site and its shaft have been replaced with `reference` and `shaft`. Some names repeat because they belong to different test classes.

The [public package](../solutions/sar-replay/) has a separate, overlapping suite of 44 tests. A fresh checkout passed all 44 on Python 3.12.2 with NumPy 2.4.3 and SciPy 1.18.1. The full refit and offline Chromium checks at 1,200 and 390 pixels also passed. Software agreement cannot establish that the physical interpretation is correct.

| Original coverage | How to check the contribution |
|---|---|
| Tracking, aperture, burst and orbit processing | `test_pipeline.py` exercises numerical kernels with synthetic inputs. Real coordinate projection and timing require source metadata. |
| Pilot, follow-up, surface, development and holdout | `test_windows.py`, `test_doppler.py` and `test_replay.py` check fitting, label isolation, the existing CSVs, drilled-contact masks and ranking. Catalogue and raster searches remain outside the replay. |
| Repeats, injection and date splits | `test_repeat.py` and `test_replay.py` check aggregation, split isolation, fixed-bin transfer and recovery from saved perturbations. |
| Registration, parallel lines and interpolation | `test_alignment.py`, `test_registration.py` and `test_replay.py` check independent regression, boundary effects, shifts and midpoint overlap. The local masks replace source geometry and global projection. |
| Site contrast, export and web display | `test_replay.py` checks plane weighting, both tails and encoded viewer fields. `browser.cjs` checks the new offline explorer. The earlier web pages and third-party digitizations are excluded. |

## Original run with site aliases

```text
python -m unittest discover -v -s tests
test_crossing_and_flank_placement (test_civil_sites.CrossingTests.test_crossing_and_flank_placement) ... ok
test_real_projection_and_timing (test_civil_sites.CrossingTests.test_real_projection_and_timing) ... ok
test_excludes_location (test_civil_sites.LearningTests.test_excludes_location) ... ok
test_gradient_and_constant_features (test_civil_sites.LearningTests.test_gradient_and_constant_features) ... ok
test_holdout_changes_cannot_affect_weights (test_civil_sites.LearningTests.test_holdout_changes_cannot_affect_weights) ... ok
test_all_scores (test_ground.GroundTests.test_all_scores) ... ok
test_desert_surface (test_ground.GroundTests.test_desert_surface) ... ok
test_frozen_selection_and_batches (test_ground.GroundTests.test_frozen_selection_and_batches) ... ok
test_grid_axis_and_sign (test_ground.GroundTests.test_grid_axis_and_sign) ... ok
test_wide_screen (test_ground.GroundTests.test_wide_screen) ... ok
test_cell_indices_and_axes (test_shaft_web.WebVolume.test_cell_indices_and_axes) ... ok
test_single_block (test_shaft_web.WebVolume.test_single_block) ... ok
test_direct_contrast (test_parallel_p10.TestParallelStack.test_direct_contrast) ... ok
test_published_endpoint (test_parallel_p10.TestParallelStack.test_published_endpoint) ... ok
test_runs_never_cross_transects (test_parallel_p10.TestParallelStack.test_runs_never_cross_transects) ... ok
test_transfer_choice_excludes_level_three (test_parallel_p10.TestParallelStack.test_transfer_choice_excludes_level_three) ... ok
test_uniform_depth_bands (test_parallel_p10.TestParallelStack.test_uniform_depth_bands) ... ok
test_viewer_contains_real_stack (test_parallel_p10.TestParallelStack.test_viewer_contains_real_stack) ... ok
test_deramp_is_crop_invariant (test_pipeline.GeometryTests.test_deramp_is_crop_invariant) ... ok
test_frequency_centroids (test_pipeline.GeometryTests.test_frequency_centroids) ... ok
test_reference_orbit_and_grid (test_pipeline.GeometryTests.test_reference_orbit_and_grid) ... ok
test_overlap_and_inverse (test_pipeline.GeometryTests.test_overlap_and_inverse) ... ok
test_complete_fft_coverage (test_pipeline.TrackingTests.test_complete_fft_coverage) ... ok
test_incremental_and_errors (test_pipeline.TrackingTests.test_incremental_and_errors) ... ok
test_overlapping_pairs (test_pipeline.TrackingTests.test_overlapping_pairs) ... ok
test_subpixel_with_global_phase (test_pipeline.TrackingTests.test_subpixel_with_global_phase) ... ok
test_export (test_registration.RegistrationTests.test_export) ... ok
test_independent_fit (test_registration.RegistrationTests.test_independent_fit) ... ok
test_reference_and_intersections (test_registration.RegistrationTests.test_reference_and_intersections) ... ok
test_translation (test_registration.RegistrationTests.test_translation) ... ok
test_aligned_and_offset (test_repeat.RepeatTests.test_aligned_and_offset) ... ok
test_date_weighting (test_repeat.RepeatTests.test_date_weighting) ... ok
test_fixed_bin_not_reselected (test_repeat.RepeatTests.test_fixed_bin_not_reselected) ... ok
test_held_out_excluded (test_repeat.RepeatTests.test_held_out_excluded) ... ok
test_one_injected_box_per_trial (test_repeat.RepeatTests.test_one_injected_box_per_trial) ... ok
test_saved_acquisitions (test_repeat.RepeatTests.test_saved_acquisitions) ... ok
test_top_credit (test_repeat.RepeatTests.test_top_credit) ... ok
test_grid_and_averages (test_site_contrast.SiteTests.test_grid_and_averages) ... ok
test_matched_planes_remove_banding (test_site_contrast.SiteTests.test_matched_planes_remove_banding) ... ok
test_negative_space_is_not_filter_rejection (test_site_contrast.SiteTests.test_negative_space_is_not_filter_rejection) ... ok
test_repeat_overlap (test_site_contrast.SiteTests.test_repeat_overlap) ... ok
test_block_transfer_rejects_phase_reversal (test_tuning.DopplerTests.test_block_transfer_rejects_phase_reversal) ... ok
test_constant_and_tied (test_tuning.DopplerTests.test_constant_and_tied) ... ok
test_exact_depth_and_trend (test_tuning.DopplerTests.test_exact_depth_and_trend) ... ok
test_frozen_choice (test_tuning.DopplerTests.test_frozen_choice) ... ok
test_permutation_equivariance (test_tuning.DopplerTests.test_permutation_equivariance) ... ok
test_site_weighting (test_tuning.DopplerTests.test_site_weighting) ... ok
test_surface_screen (test_tuning.DopplerTests.test_surface_screen) ... ok
test_all_zero_is_not_a_win (test_verification.Verification.test_all_zero_is_not_a_win) ... ok
test_centered (test_verification.Verification.test_centered) ... ok
test_mask_excludes_sides_and_deeper_bins (test_verification.Verification.test_mask_excludes_sides_and_deeper_bins) ... ok
test_no_center_preference (test_verification.Verification.test_no_center_preference) ... ok
test_bilinear (test_volume.VolumeTests.test_bilinear) ... ok
test_export (test_volume.VolumeTests.test_export) ... ok
test_shaft_holdout (test_volume.VolumeTests.test_shaft_holdout) ... ok
test_sparse_and_core (test_volume.VolumeTests.test_sparse_and_core) ... ok
test_threshold_agreement (test_volume.VolumeTests.test_threshold_agreement) ... ok

----------------------------------------------------------------------
Ran 57 tests in 0.664s

OK
```
