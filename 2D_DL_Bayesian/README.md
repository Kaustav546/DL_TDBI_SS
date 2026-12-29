# 2D_DL_Bayesian: code and data

Trans-dimensional Bayesian inversion of 2D magnetotelluric (MT) data for
isotropic resistivity, with optional sampling of static shift. The forward
response is computed by a deep-learning surrogate (EFDO) or by a
finite-difference (FD) solver. This package holds the code, a manual, and the
data, results and figure scripts of the paper.

> To be completed by the authors: paper title, authors, DOI, licence, contact.

## 1. Contents

| Folder | Content |
|---|---|
| `Inversion_Code` | The inversion (`Bayesian_Run.m`, `GetDefaultParameters.m`, sampler and FD solver in `2D_MT`), the trained EFDO network with its Python files, the training set, and example input files |
| `create_data_model` | Scripts to build true and guess models, a site layout and synthetic data |
| `Processing_code` | Processing of the chains, plots, and responses of posterior models |
| `Manual` | `TransD2D_User_Manual.pdf`: method, parameters, file formats, output, processing |
| `Data_Upload` | Data, results and figure scripts of the paper (sections 3 to 6) |

Keep the folders side by side; some scripts look for `../Inversion_Code`.

## 2. Requirements

- MATLAB (tested with R2025a on Windows).
- Statistics and Machine Learning Toolbox: Figures 11, 15 to 18, 20 and 21, and parallel tempering.
- Image Processing Toolbox: inversion with the surrogate.
- Python with `torch`, `numpy`, `scipy`, `h5py` and `pyyaml`, connected to
  MATLAB with `pyenv`: only for the surrogate. The figures, the FD solver and
  the processing do not need Python.
- `Inversion_Code/TrainDataSet.mat` (3.7 GB) is needed only to recompute the
  normalisation values of the network. They are supplied in
  `EFDO_normalizers.pt`, so an inversion also runs without the training set.

## 3. Reproducing the figures

Start MATLAB in `Data_Upload/Synthetic` (Figures 9 to 18) or
`Data_Upload/COPROD2` (Figures 19 to 21) and run the script, e.g. `Figure_9`.
The image is written to the same folder and **replaces the supplied one**. Each
script takes less than a minute. The scripts use Windows path separators (`\`).

| Figure | Shows | Files read |
|---|---|---|
| 9 | Mean, median, mode and SD: surrogate (DL) and FD inversion; ModEM model | `No_Static_DL/processed_data_DL`, `No_Static_FD/processed_data_FD`, `Model_MT_059.dat` |
| 10 | The same along two horizontal profiles, with the true model | as Figure 9; `DL_model_4_blk.dat` |
| 11 | Posterior density with depth at y = -40 and +40 km (surrogate) | `No_Static_DL/vertical_PDF_Sy`, `No_Static_DL/processed_models` (*), `Model_MT_059.dat`, `DL_model_4_blk.dat` |
| 12 | Joint distribution of nRMS and number of cells, DL and FD | `processed_models` of both runs (*) |
| 13 | Observed and predicted sounding curves at 4 sites | `4_block_data_Z_64_stat.dat`, `No_Static_FD/Fwd_Response`, `MT_Data_Model_059.dat` |
| 14 | Mean, median, mode and SD of the three static-shift tests | `processed_NS_SY`, `processed_YS_SN`, `processed_YS_SY` |
| 15, 16 | Sampled static shifts for data without static shift; histograms | `Data_No_SS_Inv_Yes_SS/dist_processed` |
| 17, 18 | Sampled static shifts against the true values; histograms | `Data_SS_Inv_Yes_SS/dist_processed`, `DL_model_4_blk.mat` |
| 19 | COPROD2: original data with static-shift sampling, corrected data without; ModEM model | `processed_data_org`, `processed_data_cor`, `C_NLCG_059.rho`, `site_names` |
| 20, 21 | COPROD2 static shifts against independently estimated factors; histograms | `dist_processed`, `factors_computed`, `site_names` |

(*) **Not included.** `No_Static_DL/processed_models.mat` and
`No_Static_FD/processed_models.mat` are not in this data set, so Figures 11 and
12 do not run as supplied. Figure 11 needs only the settings from that file;
run this once in `Synthetic` before `Figure_11`:

```matlab
load('No_Static_DL\processed_data_DL.mat','CData'); save('No_Static_DL\processed_models.mat','CData')
```

Other notes:

- `Figure_10.m` writes `4blk_models_S2.jpg` (supplied as `Figure_10.jpg`).
- Figures 1 to 8 have no script or image in this data set.
- Fonts and label positions can differ slightly between MATLAB versions.

## 4. Input data

Formats are described in the manual (section "Input files").

**`Synthetic`** (64 sites, -126 to 126 km, 32 periods from 0.042 to 1820 s, TE and TM impedances)

| File | Content |
|---|---|
| `DL_model_4_blk.dat` | True 4-block model |
| `4_block_data_Z_64_stat.dat` | Its response with 3 % noise. It has **no** static shift, despite the name |
| `DL_model_4_blk.mat` | `c_elements` (64 x 4): true static-shift factors on the impedance, column 1 TE, column 4 TM |
| `Model_MT_059.dat`, `MT_Data_Model_059.dat` | ModEM (deterministic) model and its response |

The static-shifted data (`4_block_data_Z_64_stat_Stat.dat`) are not supplied.

**`COPROD2`** (23 sites, 32 periods, TE and TM impedances)

| File | Content |
|---|---|
| `C_NLCG_059.rho` | ModEM (deterministic) model |
| `factors_computed.mat` | `stat_factor` (site x TE/TM): log10 factors on apparent resistivity; half of it applies to the impedance |
| `site_names.mat` | Site names and positions |

The COPROD2 data files used in the inversions are not supplied; their names are
in `CData.data_mt`.

`Read_Data_MT.m`, `ReadModel.m`, `tight_subplot.m` and `slanCM.m` (with
`slanCM_Data.mat`) are helper functions of the figure scripts.

## 5. Inversion results

| File (`Synthetic`) | Data | Static shift sampled | Forward solver |
|---|---|---|---|
| `No_Static_DL/processed_data_DL` | noise | no | EFDO |
| `No_Static_FD/processed_data_FD` | noise | no | FD |
| `Data_No_SS_Inv_Yes_SS/processed_NS_SY` | noise | yes | EFDO |
| `Data_SS_Inv_No_SS/processed_YS_SN` | noise + static shift | no | EFDO |
| `Data_SS_Inv_Yes_SS/processed_YS_SY` | noise + static shift | yes | EFDO |

| File (`COPROD2`) | Data | Static shift sampled | Forward solver |
|---|---|---|---|
| `processed_data_org` | original | yes | EFDO |
| `processed_data_cor` | corrected for static shift | no | EFDO |

The EFDO runs have 3 cold chains (T = 1), and 2 hot chains when static shift is
sampled; the FD run has 7 cold and 2 hot chains. All settings of a run (prior
bounds, temperatures, number of steps, file names) are in its variable `CData`.

**Code version.** These results were produced with an earlier version of the
code. The code in `Inversion_Code` has been modified since (among others the
sampler and what is stored per iteration), so a new run is not expected to
reproduce the results exactly.

## 6. Variables in the `.mat` files

| File | Variables |
|---|---|
| `processed_data_*`, `processed_NS_SY`, `processed_YS_*` | `models{s}`: maps (y x z) of log10 resistivity; s = 1 mean, 2 median, 3 mode, 4 SD (5 and 6 are not used in the figures) |
| `vertical_PDF_Sy` | `rho` (2 x depth x 15000): samples of log10 resistivity at y = -40 and +40 km; `posterior_rho` (2 x depth x bin): their probability density |
| `dist_processed` | `dist_processed` (15000 x site x TE/TM): sampled static shifts, log10 of the factor on the impedance |
| `Fwd_Response` | `Data_pred.model`: 20 posterior models, one row per cell [y (km), z (km), log10 resistivity]; `Data_pred.MTdata` (20 x site x TE/TM x period): FD responses of 20 of them |
| all runs | `CData`: settings, grid (`ygrid`, `zgrid`, km) and site information |

**nRMS.** nRMS = sqrt(sum(|residual|^2/error^2)/N) over the complex impedances,
with N the number of real values (twice the number of complex values). The
errors are standard deviations of the complex value.

## 7. Running an inversion

1. `Inversion_Code` is set up for the 4-block data without static shift
   (`4_block_data_Z_64_stat.dat`, mesh `DL_model_revised.dat`). For other data
   set the file names in `Bayesian_Run.m`.
2. Set the options in `GetDefaultParameters.m`: `DL_based_FWD` (true: EFDO,
   false: FD) and `static_bayesian` (true: sample static shift). The defaults
   are not the settings of the paper; see the manual, section "The data set of
   the paper".
3. Run `Bayesian_Run` in `Inversion_Code`, then `P0_process_chains` in
   `Processing_code` (manual, section "Using the output").

EFDO works only for the site layout and the 32 periods it was trained on; see
the manual.
