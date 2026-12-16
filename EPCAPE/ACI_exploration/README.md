# Aerosol, cloud droplets and SW transmittance at EPCAPE: a first test

Two live scripts. `aci_exploration_sw_transmittance.mlx` (1 Dec 2026) looks for the signal in the observations.
`aci_expected_signal_libradtran.mlx` (2 Dec 2026) computes with libRadtran the signal that aerosol should produce,
and is described in its own section below. `aci_exploration_lw_downwelling.mlx` (16 Dec 2026) asks the same question
about the downwelling longwave radiation, day and night; it has its own section too.

`aci_exploration_sw_transmittance.mlx` asks one question: do the EPCAPE data show a simple relationship between
aerosol, cloud droplets and the shortwave (SW) transmittance under cloud that is worth more work? It finds
single-layer, non-precipitating, overcast, liquid cloud scenes over the Scripps Pier, groups them by CCN, by
accumulation-mode aerosol number and by droplet number, and compares the SW transmittance of the groups at the same
liquid water path (LWP). Albedo is left for later. The physics and the candidate questions come from Section 12 of
`ACI_Radiative_Impacts_Literature_Review_v4.docx`; the cautions from the 5 Oct 2026 meeting with Dan Lubin.

## How to run
Open the live script in MATLAB R2024b with this folder as the current folder and press Run. Every setting is in
Part 2. With the cache `output/aci_exploration_inputs.mat` a run takes about 20 s (timed in batch mode on Andrew's
Mac, MATLAB start-up included; the Live Editor also has to draw the outputs). Without that cache the inputs are read
again: a few seconds more when the caches of the `SW_trans_vs_CCN` scripts exist (`epcape_1min_inputs.mat`,
`ndrop_1min_<qc>.mat`), several minutes when the 1-min grid has to be built from the netCDF files (not timed here).
The random seed is `S.rngSeed` and is saved with the other settings in `output/aci_exploration_settings.json`.

The live script is saved with its outputs (49 printouts, 8 figures), so it can be read without running it. They
are the numbers of the 1 Dec 2026 run: the script was run again on 2 Dec 2026, after dated update notes were added
to its text, and the printed output was identical.

`plain_text/aci_exploration_sw_transmittance_plain.m` is the same code as an ordinary script (the live script is
generated from it). To run it: `addpath('plain_text'); aci_exploration_sw_transmittance_plain` from this folder.
To regenerate the live script after editing the plain file (this writes it without outputs; the second line runs
it and stores them; both are undocumented internal MATLAB functions, tested in R2024b only):

```matlab
matlab.internal.liveeditor.openAndSave(fullfile(pwd, 'plain_text', 'aci_exploration_sw_transmittance_plain.m'), ...
                                       fullfile(pwd, 'aci_exploration_sw_transmittance.mlx'))
matlab.internal.liveeditor.executeAndSave(fullfile(pwd, 'aci_exploration_sw_transmittance.mlx'))
```

Edits made to the `.mlx` in the Live Editor are not copied back to the plain file, and regenerating overwrites them.

## What it found (run of 1 Dec 2026; brackets are 95 % day-block bootstrap intervals)
The model is `ln(1/T_SW - 1) = b0 + b_LWP ln(LWP) + b_a ln(aerosol) + b_mu mu0`. For an adiabatic cloud and the
two-stream transmittance, `b_LWP = 5/6` and `0 <= b_a <= 1/3` (`b_a = ACI_N / 3`). The combination is Claude's own
derivation from Eqs. 7.20 and 7.21 of the review, not a published result; see Part 1 of the script. The libRadtran
calculation of the companion script puts the upper limit of `b_a` at 0.40 instead of 1/3.

| | result |
|---|---|
| scenes | 1391 half-hour scenes (696 h) on 164 days, 94 % of them April-September; 922 with CCN, 1043 with N_acc |
| LWP exponent `b_LWP` | 0.82 [0.77, 0.87] (theory 0.83); R² 0.84 |
| `b_a`, CCN at 0.2 % | **+0.18 [+0.07, +0.32]** (922 scenes, 111 days) |
| `b_a`, accumulation-mode number | **+0.21 [+0.13, +0.30]** (1043 scenes, 125 days) |
| `b_a`, Aitken-mode number (negative control) | -0.02 [-0.07, +0.03] |
| in transmittance | doubling the aerosol lowers T_SW by about 0.03 (0.38 to 0.35 at LWP 70 g m⁻², SZA 45°) |
| robustness | all 38 subset and model-variant fits are positive (0.09 to 0.31); 30 of 38 intervals exclude zero |
| within days only | N_acc 0.11 [0.00, 0.21]; CCN 0.17 [-0.03, 0.37] |
| droplet number vs aerosol (ACI_N) | N_acc: 0.36 [0.12, 0.53] (FM-120), 0.35 [0.10, 0.60] (NDROP); CCN: 0.16 [-0.16, 0.40], 0.10 [-0.16, 0.37] |
| LWP not held fixed | CCN +0.01 [-0.17, +0.18]; N_acc +0.13 [-0.00, +0.27] |
| LWP vs CCN | d ln LWP / d ln CCN = -0.21 [-0.40, -0.02] |

**Verdict (Claude's assessment): worth pursuing.** Moderate confidence that an aerosol-linked signal exists in the
transmittance at fixed LWP. Low confidence that it is the Twomey effect: the measured droplet response is about half
of what the transmittance response would need, the between-day response is twice the within-day response for N_acc
(weather or air mass may contribute), absorbing aerosol is not ruled out, and with LWP free the CCN signal vanishes
because LWP is lower when CCN is high. The coupled/decoupled and aerosol-class contrasts of Section 12.3 are not
resolved with one year of daytime scenes. Part 11 of the script gives the reasoning and the suggested next steps.
The first of them, a libRadtran calculation of the signal to expect, is done: next section.

## The signal to expect: `aci_expected_signal_libradtran.mlx` (2 Dec 2026)
libRadtran (`uvspec`: DISORT with 16 streams, REPTRAN coarse bands, Mie droplets) computes the SW transmittance
under an adiabatic cloud (Grosvenor et al. 2018, Sec. 2.2) on a grid of 9 liquid water paths x 7 droplet numbers x
9 sun angles. The grid is interpolated to the LWP and sun angle of every observed scene. Everything this script
computes is simulated; the observations are the scene table of the first script.

**How to run.** Run the first script once: it writes `output/aci_cloud_scenes_30min.csv`, `aci_verdict_table.csv`
and `aci_exploration_settings.json`, which this script reads. Then open the live script and press Run. The
radiative transfer results are cached in `output/libradtran_*.mat`; with the cache a run takes about 20 s in batch
mode. Without it `uvspec` runs about 1400 times, which took 8.6 min on Andrew's Mac with six runs at a time. A
cache is reused only when the requested cases and settings are identical, and `R.rerun = true` forces a new
calculation. libRadtran 2.0.6 is expected in `/Users/andrewbuggee/Documents/libRadtran-2.0.6` (`R.libradtranFolder`
in Part 2). The `uvspec` input and output files are written to `EPCAPE_ACI_expected_signal/` inside that folder,
which is outside this repository. The plain source is `plain_text/aci_expected_signal_libradtran_plain.m`; the live
script is regenerated from it as shown above.

**What it found** (run of 2 Dec 2026; brackets are 95 % day-block bootstrap intervals)

| | result |
|---|---|
| closure | the first script's regression fitted to simulated scenes: `b_LWP` 0.80, `b_mu` -1.10; observed 0.82 [0.77, 0.86] and -1.11 [-1.20, -1.02]. No input was adjusted to the scenes |
| Twomey ceiling for `b_a` | `d ln tau* / d ln N_d` = 0.40 (0.32 to 0.47 over the scenes), not 1/3: the asymmetry parameter falls for smaller droplets (+0.06), and the sun angle moves the value around 1/3 |
| in transmittance | doubling N_d lowers T_SW by 0.066 at LWP 70 g m⁻², SZA 45° (two-stream: 0.055) |
| radiative droplet number N_rad | the N_d at which the model returns the measured T_SW: median 269 cm⁻³ (286 against NDROP's 287 in the scenes with both). Not independent of T_SW. The assumed inputs move it by up to 25 % each |
| droplet response the signal requires | ACI_N = 0.45 [0.20, 0.74] (CCN), 0.55 [0.33, 0.77] (N_acc); Aitken control 0.00 [-0.09, +0.11] |
| the same within days, sun angle kept | 0.46 [0.06, 0.87] (CCN), 0.36 [0.11, 0.62] (N_acc); control 0.08 [-0.03, 0.18] |
| what the measured droplet response gives | N_acc: `b_a` 0.14 against 0.21 observed (two-thirds); CCN: 0.06 or 0.04 against 0.18 (a third, a fifth) |
| aerosol scattering | -0.027 to -0.029 in T_SW per unit optical depth; doubling an optical depth of 0.1 gives 9 % of the observed response |
| aerosol absorption | -0.6 (below or above the cloud) to -0.8 (inside) per unit absorption optical depth; 0.04 to 0.05 needed; the Pier black carbon gives 0.0002 to 0.0004, 1 % of the observed response |
| unexplained remainder | N_rad falls with the height of the sun: -0.21 [-0.42, -0.00] per unit mu0, which is -14 % from a low to a high sun, or 0.015 in T_SW; stronger within days (-0.4) |
| numerical checks | interpolation error at most 0.0014 in T_SW; Kato bands with Hu and Stamnes against REPTRAN with Mie: 0.004 rms; streams and layers: 0.0002 or less |

**What it changes (Claude's assessment).** The verdict stands. Three things are firmer. The method: a model with
no adjusted input reproduces the LWP and sun-angle dependence, and the sun-angle term of the first script is no
longer empirical. The size of the signal: about half of the Twomey ceiling of 0.40. One alternative is removed:
extinction by the aerosol measured at the Pier (smoke above the cloud is not tested). Unchanged: the measured
droplet response is weaker than required, days differ in more than aerosol, and the model cloud is horizontally
uniform, so it says nothing about cloud structure. Part 11 of the script lists the next steps; the first is the
plane-parallel bias of each scene, from the model and the 1-min LWP.

**What is from a source and what is not.** The adiabatic cloud relations are Grosvenor et al. (2018, Eqs. 6 to 10,
14, 17). Claude's own, and marked where they appear: the rearrangements of those relations, the names S_N, S_L and
"radiative droplet number", the reduction of the aerosol runs to two slopes, and the Eddington-based account of the
sun-angle dependence. The Eddington expression itself is written from memory, with no reference attached; it is
checked only against the libRadtran runs (within 0.01 in S_N).

## The longwave: `aci_exploration_lw_downwelling.mlx` (16 Dec 2026)
The longwave (LW) companion of `aci_exploration_sw_transmittance_ver2.mlx`. It asks whether the downwelling LW
irradiance at the Pier responds to the aerosol when there is cloud overhead, by day and by night, as Lubin and
Vogelmann (2006) found at Barrow. Part 1 explains the physics with equations and citations. The data are those of the
broadband pyrgeometer (ARM product `radflux1long`). The AERI spectra that Lubin and Vogelmann used are not on disk;
ARM has them for the Pier (datastream `epcaerich1M1.b1`).

**How to run.** Open it in MATLAB (written with R2026b) and press Run. It needs three files of the other scripts in
`output/` (`aci_exploration_inputs.mat`, `aci_verdict_table.csv`, `libradtran_grid_reptran_mie.mat`) and libRadtran
2.0.6. The first run takes about 8 minutes, most of them in `uvspec` (478 runs); with the caches in
`output/lw_downwelling/` it takes about 1 minute. Delete `libradtran_lw_*.mat` there to repeat the calculations. The
`uvspec` files are written to `EPCAPE_LW_expected_signal/` inside the libRadtran folder, outside this repository. The
plain source is `plain_text/aci_exploration_lw_downwelling_plain.m`; the live script is regenerated from it as shown
above (done in batch mode with R2026b).

**What it found** (brackets are 95 % day-block bootstrap intervals; "per unit ln" is at fixed LWP, air temperature,
cloud-base temperature, vapor pressure and sun)

| | result |
|---|---|
| scenes | 3732 half-hour scenes (1866 h) on 202 days, 50 % of them at night; 27 % have an LWP below 40 g m⁻² |
| how black the clouds are | effective emissivity 0.95 at about 35 g m⁻², 0.99 at about 60, 1.00 above 100; three times the water adds 0.6 [0.3, 1.0] W m⁻² |
| closure | libRadtran with the radiosondes minus the pyrgeometer: -2.3 ± 2.0 W m⁻² under black cloud (145 launches), -5.7 ± 4.0 under clear sky (194) |
| signal to expect (libRadtran) | per unit ln N_d: 3.0 W m⁻² near 8 g m⁻², 0.7 at 40, 0.2 at 70. The SW effect is 9 times larger at 15 g m⁻² and 130 times at 70 |
| nothing held fixed | +12.5 [8.4, 16.3] W m⁻² per unit ln CCN, as large under black cloud: weather |
| thin cloud (5-40 g m⁻²) | CCN +0.1 [-1.5, +1.8], N_acc +0.4 [-1.2, +2.4] W m⁻² per unit ln; expected 0.6; detectable about 2.4 |
| nearly black cloud (40-100) | CCN +1.7 [+1.1, +2.5], N_acc +1.1 [+0.6, +1.6], where droplets can supply 0.3 at most; absent within single days |
| black cloud (100-300, control) | +0.7 [-0.2, +1.5] and +0.7 [+0.2, +1.1]: what the weather leaves in the fit |
| aerosol classes, thin cloud | Broad Aitken minus Bimodal: -3.0 [-4.8, -1.2] W m⁻²; absent within single days, halved by season and patchiness |
| doubling N_acc at fixed LWP | SW -11.8 [-16.7, -7.3] W m⁻², LW +0.1 expected (24-h means under cloud, April-September) |

**Verdict (Claude's assessment).** The broadband longwave at the Pier cannot show the longwave indirect effect: the
clouds are mostly black, and the expected signal in the thin ones is a quarter of what these data could detect. More
data of the same kind would not change that (17 to 19 times as many days). It is worth keeping for the surface energy
budget. The effect itself is worth one more try with the AERI spectra. Two leads: the Broad Aitken contrast, and
patchier cloud in cleaner air.

**What is from a source and what is not.** The emissivity law and the split into geometric and volume absorption come
from Stephens' notes, Garrett et al. (2002) and Lubin and Vogelmann (2006). Claude's own, and marked where they
appear: the effective emissivity at the surface, the size sensitivity s, the sensitivity dF/d ln N_a built from them,
and the split of the raw slope into parts. The Bibliography of the script says which papers were read and which are
known from the abstract only.

## What is and is not independent
T_SW (pyranometer), LWP (microwave radiometer), the in situ aerosol at the Pier and the FM-120 at Mt. Soledad are
independent of each other. The MFRSR optical depth is another transmitted-light measurement; the MFRSR effective
radius and the NDROP droplet number are computed from that optical depth and the LWP. So at fixed LWP a relationship
between T_SW and NDROP N_d or MFRSR r_e is partly built in. Those panels are in the script because they were asked
for, and are labelled.

## Data
All paths are set in Part 3 (`dataDir`). Everything was already on disk except the surface meteorology, added on
1 Dec 2026 as product `met_M1` in the Python project's `config.yaml` (for the LCL and the coupled/decoupled test):

```bash
cd /Users/andrewbuggee/Documents/VS_CODE/Python-Research/EPCAPE && python download_data/download_arm.py met_M1 && python download_data/combine_product.py met_M1
```

The longwave script needs nothing new. It reads the longwave columns of the RADFLUX file that the shortwave script uses
already (`radflux_M1_*.nc`) and the radiosonde launches in `arm_subset/pblh_sonde_M1`.

Two things about the posted aerosol file `EPCAPE_PSD_fits.txt` that affect the results (the counts, quotes and
sources are in the header of `functions/hourly_pier_size_distribution.m`):
- **Mode fits exist for the Bimodal and Broad Aitken classes only.** All 29,849 Broad Accumulation rows at the Pier
  are NaN. This is how the fits were made, not a fault in the file: Dedrick et al. (2026, supplement Text S2 and
  Table 2) count a Broad Accumulation distribution as one accumulation mode, and Jeramy Dedrick's code keeps the fits
  of classes 2 and 3 only ("Filter by bimodality", lines 427-451 of
  `../supersaturation/EPCAPE_Pier_supersaturation_v5b_JD.m`). So N_acc results leave out most Broad Accumulation
  aerosol (about a fifth of the scenes). The CCN counter has no such gap. A number that covers every class would
  have to come from the size distributions themselves (the ARM SMPS at the Pier; not downloaded).
- **Mode numbers stuck at 0, 500 or 8000 cm⁻³** in 15 % of the fits (Aitken number at 500 in 12.6 %). These are read
  as bounds and a starting value of the fitting routine, and those fits are not used. That reading is Claude's
  inference; the read-me, the paper and its supplement give no bounds for the number. Worth confirming with Jeramy
  Dedrick.

## Output (`output/`)
`aci_cloud_scenes_30min.csv` (one row per scene), `aci_response_summary.csv` (every fit of Figure 8),
`aci_exploration_settings.json`, `aci_verdict_table.csv` (the fits of the verdict table at full precision; the
companion script reads it), `fig1` ... `fig8` (PNG), and the cache `aci_exploration_inputs.mat`.

From the companion script: `libradtran_<set>.mat` and `.csv` for the six sets of runs (`grid_reptran_mie`,
`grid_kato2_hu`, `offgrid`, `diagnostics`, `assumptions`, `aerosol`; the `.mat` is the cache),
`aci_radiative_droplet_number.csv` (N_rad of every scene), `aci_expected_signal_summary.csv`,
`aci_expected_signal_settings.json` (settings and seed), and `rt_fig1` ... `rt_fig6` (PNG).

From the longwave script, all in `output/lw_downwelling/`: `lw_scene_windows.csv` (one row per scene),
`lw_response_summary.csv` (every fit of its Figure 12), `lw_verdict_table.csv`, `lw_settings.json` (settings and
seed), `lw_fig1` ... `lw_fig13` (PNG), the model atmospheres (`.dat`), and the caches `libradtran_lw_grid.mat`,
`libradtran_lw_sensitivity.mat`, `libradtran_lw_closure.mat` and `sonde_low_levels.mat`.

## functions/
| File | What |
|---|---|
| `load_epcape_aci_inputs.m` | everything on one 1-min grid plus the hourly aerosol tables, with a versioned cache |
| `read_mfrsr_cldod_1min.m`, `read_surface_met_1min.m`, `lcl_height_m.m` | MFRSR optical depth / r_e / sky cover; surface met; lifting condensation level |
| `hourly_pier_size_distribution.m`, `hourly_fm120_in_cloud.m` | hourly N_acc, N_ait and class at the Pier; hourly in-cloud FM-120 means at Mt. Soledad |
| `find_cloud_scenes.m`, `build_scene_windows.m` | the minute-by-minute filters and their cascade; the 30-min scene table |
| `fit_linear_model_block_bootstrap.m` | least squares with a day-block bootstrap (seeded) |
| `split_within_between.m`, `adjust_for_covariates.m`, `quantile_groups.m`, `binned_statistics.m`, `summarize_groups.m`, `mean_block_bootstrap.m` | within/between-day split, adjustment to reference LWP and sun angle, grouping |
| `fit_coefficient.m`, `add_summary_row.m`, `safe_log.m`, `group_names.m` | small helpers |
| `plot_*.m`, `aci_plot_style.m`, `apply_nice_log_ticks.m` | the eight figures (drawn invisibly, saved, then shown) |
| `adiabatic_lwc_lapse_rate.m`, `adiabatic_cloud_profile.m` | companion script: condensation rate c_w; the layers of an adiabatic cloud (LWC, r_e) from LWP and N_d |
| `write_uvspec_cloud_file.m`, `write_uvspec_aerosol_files.m`, `write_uvspec_input_file.m`, `run_uvspec_batch.m`, `read_uvspec_broadband.m` | companion script: the `uvspec` files, the parallel runs, the broadband irradiances |
| `libradtran_sw_transmittance.m` | companion script: a table of cases in, T_SW out; writes the files, runs `uvspec`, caches the result |
| `transmittance_grid_interpolant.m`, `radiative_droplet_number.m` | companion script: interpolation of the grid; the N_d that matches a measured T_SW |
| `plot_rt_*.m`, `plot_scenes_on_rt_isolines.m` | companion script: its six figures |
| `read_radflux_lw.m`, `add_longwave_columns.m`, `cloud_base_temperature_K.m` | longwave script: LW down and its clear-sky estimate with quality control; the new columns of the 1-min grid; the temperature at cloud base from the surface air, the LCL and the ceilometer |
| `find_cloud_scenes_lw.m`, `build_scene_windows_lw.m` | longwave script: the filters without the daylight conditions; the 30-min scene table, night included |
| `read_sonde_profile.m`, `read_sonde_low_levels.m`, `launches_with_surface_data.m` | longwave script: the radiosondes, their lowest 3 km, and the surface measurements around each launch |
| `droplet_mass_absorption.m` | longwave script: the absorption coefficient of droplets per gram of water, and its size sensitivity, from the Mie table |
| `low_cloud_sounding.m`, `write_uvspec_atmosphere_file.m`, `libradtran_lw_downwelling.m`, `sonde_lw_closure.m` | longwave script: model atmosphere, `uvspec` runs (a table of cases in, LW down out, cached), and the comparison with the pyrgeometer |
| `lwp_binned_contrast.m`, `variance_shares.m`, `leave_one_group_out.m`, `lwp_error_clear_sky.m`, `shared_lwp_error_slopes.m` | longwave script: high-minus-low contrast in LWP bins, share of the variance per predictor, one month left out, the LWP error and the false slopes it makes |
| `plot_lw_*.m`, `plot_emissivity_vs_lwp.m`, `plot_estimates_by_lwp.m`, `plot_variance_shares.m`, `plot_residual_time_series.m` | longwave script: its figures |
| `estimate_text.m`, `show_table.m` | longwave script: an estimate with its interval as text; a table printed without quotation marks |

Dependencies: `../SW_trans_vs_CCN/functions`, `../SW_transmittance`, `../Dedrick_2026_coupled_cases`,
`../supersaturation/functions` (added to the path by the script). The companion script needs `functions/`,
`../supersaturation/functions` and a libRadtran 2.0.6 installation.

## Caveats
- Scenes within a day are strongly correlated (lag-1 autocorrelation of the residuals 0.79). The evidence is about
  110-125 days, which is why every interval resamples whole days.
- The filters, the 30-min window and the model form were chosen while looking at these data; about 45 overlapping
  fits are shown. Read Figure 8 for consistency of sign and size, not for the count of significant lines.
- "Liquid" is a height proxy (cloud top and base below 3 km). The Pier CCN and size-distribution values are hourly.
- The expected signal and the aerosol-extinction estimates of the first script are two-stream back-of-envelope
  numbers. The companion script replaces them with radiative transfer calculations.
- The model cloud of the companion script is plane-parallel, horizontally uniform and adiabatic. Its inputs that
  were assumed, not measured: precipitable water 20 mm, surface albedo 0.06, adiabatic fraction 0.8, k = 0.80, and
  the background aerosol (optical depth 0.10, single-scattering albedo 0.97, asymmetry parameter 0.70). Part 10 of
  the script shows what each one does; the surface albedo matters most.
- The black-carbon estimate uses a mass absorption cross-section quoted from memory (7.5 m² g⁻¹, Bond and
  Bergstrom 2006) and surface measurements, which do not see a smoke layer above the cloud.
