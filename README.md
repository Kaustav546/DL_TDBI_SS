# 2D_DL_Bayesian

**Code for:** *Transdimensional Bayesian inversion of 2D Magnetotelluric
data with Static Shift using Deep Learning based surrogate
modeling*

This repository provides the MATLAB/Python implementation, data, inversion results and figure scripts for the manuscript. The code implements a **trans-dimensional Bayesian inversion** of 2D magnetotelluric (MT) data for isotropic resistivity, with optional joint sampling of **static-shift factors**. The forward response in each sampling step is computed either by **EFDO**, a trained deep-learning surrogate (DLS), or by a finite-difference (FD) solver.

## Overview

Gradient-based inversion of MT data usually returns a single model, with little appraisal of how well the model parameters are constrained. Trans-dimensional Bayesian inversion generates an ensemble of models from the posterior distribution, which quantifies the uncertainty of every model parameter, and lets the data decide the number of model cells. The cost is high: a 2D MT inversion of this type needs millions of forward simulations.

This code removes that bottleneck by replacing the FD forward solver with a deep-learning MT forward solver used as a surrogate inside the sampler. The framework can also treat static-shift factors as unknown parameters and estimate them jointly with the resistivity model, which reduces the effect of galvanic distortion.

**Highlights**

- More than an order-of-magnitude speed-up over the FD forward solver on synthetic data, with comparable results
- Joint estimation of static shift, with uncertainty, for TE and TM modes
- Field application to a subset of COPROD2 (central 260 km of the profile): a 4 km thick sedimentary layer over a resistive basement, and the conductive North American Central Plains anomaly in the centre of the profile
- Results consistent with previous deterministic studies, plus uncertainty estimates for resistivity and static shift

## Code Availability

- **Code name:** `2D_DL_Bayesian`
- **Repository:** <https://github.com/Kaustav546/DL_TDBI_SS.git>
- **Programming language:** MATLAB (inversion, processing, figures); Python/PyTorch (DLS)
- **License:** HMCMT is freely available under the MIT License. For more details, please refer to the <https://github.com/Kaustav546/DL_TDBI_SS/blob/main/LICENSE>.
- **Main purpose:** Reproduce the synthetic 4-block and COPROD2 inversion results and Figures 9 to 21 of the manuscript.
- **Workflow included:** Yes. The released code includes model and synthetic-data generation, the trans-dimensional MCMC sampler with parallel tempering, the DLS and the FD solver, static-shift sampling, chain processing, posterior statistics and the figure scripts.

## Repository Structure

```text
2D_DL_Bayesian/
├── Inversion_Code/              # Inversion: Bayesian_Run.m, GetDefaultParameters.m
│   ├── 2D_MT/                   # Sampler and FD forward solver
│   ├── EFDO network + .py files # DLS and its Python files
│   ├── EFDO_normalizers.pt      # Normalisation values of the network
│   ├── TrainDataSet.mat         # Training set (3.7 GB, optional)
│   └── example input files
├── create_data_model/           # Build true/guess models, site layout, synthetic data
├── Processing_code/             # Chain processing, plots, responses of posterior models
├── Manual/
│   └── TransD2D_User_Manual.pdf # Method, parameters, file formats, output, processing
├── Data_Upload/                 # Data, results and figure scripts of the paper
│   ├── Synthetic/               # Figures 9 to 18
│   └── COPROD2/                 # Figures 19 to 21
├── LICENSE
└── README.md
```

Keep the folders side by side; some scripts look for `../Inversion_Code`.

## Dependencies

**MATLAB** (tested with R2025a on Windows) with:

- Statistics and Machine Learning Toolbox: Figures 11, 15 to 18, 20 and 21, and parallel tempering
- Image Processing Toolbox: inversion with the DLS

**Python** (only for the DLS), connected to MATLAB with `pyenv`:

- `torch`
- `numpy`
- `scipy`
- `h5py`
- `pyyaml`

A minimal Python environment can be created with:

```bash
conda create -n dl-bayesian python=3.10
conda activate dl-bayesian
pip install torch numpy scipy h5py pyyaml
```

Then point MATLAB to it:

```matlab
pyenv('Version', 'path/to/envs/dl-bayesian/python.exe')
```

The figures, the FD solver and the processing do not need Python.

`Inversion_Code/load_EFDO.m` loads the DLS and reports missing packages
with the `pip` command that installs them. If MATLAB reports a `DLL load failed`
error from a Python library, restart MATLAB, run
`pyenv('ExecutionMode', 'OutOfProcess')` once and run again (each prediction is
then slower).

`TrainDataSet.mat` (3.7 GB) is needed only to recompute the normalisation values of the network. They are supplied in `EFDO_normalizers.pt`, so an inversion also runs without the training set.

## Tested Environment

- OS: Windows (the figure scripts use Windows path separators `\`)
- MATLAB: R2025a; DLS loading and a short inversion also checked with R2025b on Windows 11
- Python 3.10.11, PyTorch 2.5.1 (CUDA 12.1), NumPy 2.2.6, SciPy 1.15.3, h5py 3.16.0, PyYAML 6.0.3
- Execution mode: CUDA GPU for EFDO (checked on an NVIDIA RTX 4000 SFF Ada), Python running inside MATLAB



## Hardware Requirements

An NVIDIA GPU is strongly recommended for the DLS. Without one, use
the FD solver (`CData.DL_based_FWD = false` in `GetDefaultParameters.m`), which
was faster than EFDO on the CPU in the test below and needs no Python.

**Test machine:** Intel Core i9-14900K (24 cores, 32 threads), 64 GB RAM, NVIDIA
RTX 4000 SFF Ada (20 GB, driver 528.89), Windows 11, MATLAB R2025b and the Python
environment listed above.

**Measured with `Bayesian_Run.m`** on the synthetic example (64 sites, 32
periods, one chain at T = 1):

| Forward solver | Time per iteration | Estimated time, 30,000 iterations | Peak RAM (MATLAB incl. Python) |
|---|---|---|---|
| EFDO, GPU | 0.033 s | 17 minutes | 6.3 GB |
| FD, CPU | 0.77 s | 6.4 hours | 0.7 GB |
| EFDO, CPU only | 3.4 s | 28 hours | not measured |

- The test runs were short: 600 iterations (GPU), 200 (CPU only) and 80 (FD).
  The full-run times are extrapolations to the default 300 steps of 100
  iterations, not timed runs.
- One iteration can need more than one forward computation (delayed rejection).
- Chains run one after another, so the time grows in proportion to the number of
  chains.
- PyTorch reserved at most 0.65 GB of GPU memory, so a much smaller GPU than the
  one tested should be enough (not tested).
- From the RAM figures, 16 GB should be enough (not tested).

[Authors: add the hardware and run times used for the paper.]

The figure scripts each run in less than a minute on a standard computer.

## Input Data

**Synthetic** (64 sites, -126 to 126 km, 32 periods from 0.042 to 1820 s, TE and TM impedances), in `Data_Upload/Synthetic`:

| File | Content |
|---|---|
| `DL_model_4_blk.dat` | True 4-block model |
| `4_block_data_Z_64_stat.dat` | Its response with 3 % noise. It has **no** static shift, despite the name |
| `DL_model_4_blk.mat` | `c_elements` (64 x 4): true static-shift factors on the impedance, column 1 TE, column 4 TM |
| `Model_MT_059.dat`, `MT_Data_Model_059.dat` | ModEM (deterministic) model and its response |

The static-shifted data (`4_block_data_Z_64_stat_Stat.dat`) are not supplied.

**COPROD2** (23 sites, 32 periods, TE and TM impedances), in `Data_Upload/COPROD2`:

| File | Content |
|---|---|
| `C_NLCG_059.rho` | ModEM (deterministic) model |
| `factors_computed.mat` | `stat_factor` (site x TE/TM): log10 factors on apparent resistivity; half of it applies to the impedance |
| `site_names.mat` | Site names and positions |

The COPROD2 data files used in the inversions are not supplied; their names are in `CData.data_mt`. File formats are described in the manual (section "Input files").

## Running an Inversion

The steps below run the supplied synthetic example (4-block data without static
shift).

### Step 1: Get the code

```bash
git clone https://github.com/[user]/[repo].git
```

Or download and unzip the archive. Keep the folders side by side.

### Step 2: Set up Python (DLS)

Skip this step if you use the FD solver (`CData.DL_based_FWD = false`).

1. Create the environment as shown under [Dependencies](#dependencies).
2. For an NVIDIA GPU, install the CUDA build of PyTorch with the command given
   on <https://pytorch.org/get-started/locally/>. On Windows, a plain
   `pip install torch` installs a CPU-only build.
3. Check the GPU. This should print `True`:

   ```bash
   python -c "import torch; print(torch.cuda.is_available())"
   ```

4. In a fresh MATLAB session, select that Python (needed only once):

   ```matlab
   pyenv('Version', 'C:\path\to\envs\dl-bayesian\python.exe')
   ```

### Step 3: Choose the data and starting model

`Inversion_Code/Bayesian_Run.m` is already set for the example. For other data,
copy the files into `Inversion_Code` and edit these lines:

```matlab
folder_name      = '4_block_data_Z_64_stat';      % folder for a copy of the chains
CData.data_mt    = '4_block_data_Z_64_stat.dat';  % MT data file
CData.model_file = 'DL_model_revised.dat';        % mesh and starting model
```

EFDO predicts at 64 sites (y = -126 to 126 km, every 4 km) and 32 periods
(0.042 to 1820 s). For other site positions, set
`CData.interpolation_required = true`. For other periods, use the FD solver.

### Step 4: Set the inversion options

Edit `Inversion_Code/GetDefaultParameters.m`:

| Setting | Default | Meaning |
|---|---|---|
| `CData.DL_based_FWD` | `true` | `true`: DLS; `false`: FD solver |
| `CData.static_bayesian` | `false` | `true`: Sample static shifts; `false`: Without static shifts |
| `CData.temperature` | `[1]` | One entry per chain; values above 1 are hot chains for parallel tempering |
| `CData.nsteps`, `CData.nsamples` | `300`, `100` | Steps, and iterations per step |
| `CData.minnodes`, `CData.maxnodes` | `5`, `50` | Range of the number of cells |

The defaults are not the settings of the paper; the extact parameter to reproduce our work, is available in the paper.

For a quick first test, set `CData.nsteps = 10`.

### Step 5: Run the inversion

```matlab
cd Inversion_Code
Bayesian_Run
```

With EFDO, the command window shows `loading EFDO network`, then `Using GPU`
(or `Using CPU`), then `MCMC Procedure Starts`. Each step prints the acceptance
ratio, nRMS and number of cells of every chain.

The run writes:

- `MT_TD_Chain_001.mat`, `002`, ...: one file per chain, saved every 5 steps and
  at the last step
- a copy of the chain files in the folder named by `folder_name`
- `LogFile.dat`: the progress log, overwritten at every start

### Step 6: Stop, resume or start again

- To stop a run, press `Ctrl+C` in MATLAB.
- To resume, run `Bayesian_Run` again. It continues from the chain files in `Inversion_Code`, that is, from the last saved step. To extend a finished run, increase `CData.nsteps` first.
- To start a new inversion, move the `MT_TD_Chain_*.mat` files out of `Inversion_Code` first. Do this whenever you change the data, the starting model or the sampler settings.

### Step 7: Process and plot the results

```matlab
cd ../Processing_code
P0_process_chains            % posterior statistics
P1_plot_chain_convergence    % nRMS and number of cells against iteration
P2_plot_rho_maps             % mean, median, mode and uncertainty maps
P4_plot_distogram            % resistivity probability against depth
```

`P0_process_chains` discards the first 20 steps as burn-in
(`steps_discard`), so the run must be longer than that. Check the convergence
plot and adjust the burn-in before using the maps.

`P5_compute_model_responses` (optional) computes the responses of posterior
models.

## Reproducing the Figures

Start MATLAB in `Data_Upload/Synthetic` (Figures 9 to 18) or `Data_Upload/COPROD2` (Figures 19 to 21) and run the script, e.g. `Figure_9`. The image is written to the same folder and **replaces the supplied one**.

| Figure | Shows | Files read |
|---|---|---|
| 9 | Mean, median, mode and SD: DLS and FD inversion; ModEM model | `No_Static_DL/processed_data_DL.mat`, `No_Static_FD/processed_data_FD.mat`, `Model_MT_059.dat` |
| 10 | Plot the results along two horizontal profiles, with the true model as shown in Figure 9 | `\No_Static_DL\processed_data_DL.mat`, `\No_Static_FD\processed_data_FD.mat`, `DL_model_4_blk.dat`, `Model_MT_059.dat` |
| 11 | Marginal posterior distribution with depth at y = -40 and +40 km (DLS,true model, ModEM) | `No_Static_DL/vertical_PDF_Sy.mat`, `No_Static_DL/processed_models.mat`, `Model_MT_059.dat`, `DL_model_4_blk.dat` |
| 12 | Joint distribution of Voronoi cells and nRMS, DLS and FD | `\No_Static_DL\processed_models.mat` |
| 13 | Observed and predicted sounding curves at 4 sites | `4_block_data_Z_64_stat.dat`, `\No_Static_FD\Fwd_Response.mat`, `MT_Data_Model_059.dat` |
| 14 | Mean, median, mode and SD of the three static-shift(SS) tests(a-d: inverting the noisy dataset, e-f: static-shifted noisy dataset without SS inside inversion, i-l: static-shifted noisy dataset with SS inside inversion) | `\Data_No_SS_Inv_Yes_SS\processed_NS_SY.mat`, `\Data_SS_Inv_No_SS\processed_YS_SN.mat`, `\Data_SS_Inv_Yes_SS\processed_YS_SY.mat` |
| 15, 16 | Site-wise static shift factors and distribution for Run3 in synthetic data ; histograms and posterior distribution | `\Data_No_SS_Inv_Yes_SS\dist_processed.mat` |
| 17, 18 | Site-wise static shift factors and distribution for Run5 in synthetic data ; histograms and posterior distribution | `\Data_SS_Inv_Yes_SS\dist_processed.mat`, `DL_model_4_blk.mat` |
| 19 | COPROD2 data inversion: original and, static corrected data; ModEM model | `site_names.mat`, `C_NLCG_059.rho`, `processed_data_org.mat`, `processed_data_cor.mat` |
| 20, 21 | Site-wise SS factor and distribution for the COPROD2 data; histograms and posterior distribution | `dist_processed.mat`, `site_names.mat`, `factors_computed.mat` |

(*) **Not included.** `No_Static_DL/processed_models.mat` and `No_Static_FD/processed_models.mat` are not in this data set, so Figures 11 and 12 do not run as supplied. Figure 11 needs only the settings from that file; run this once in `Synthetic` before `Figure_11`:

```matlab
load('No_Static_DL\processed_data_DL.mat','CData'); save('No_Static_DL\processed_models.mat','CData')
```

Other notes:

- `Figure_10.m` writes `4blk_models_S2.jpg` (supplied as `Figure_10.jpg`).
- Figures 1 to 8 have no script or image in this data set.
- Fonts and label positions can differ slightly between MATLAB versions.
- `Read_Data_MT.m`, `ReadModel.m`, `tight_subplot.m` and `slanCM.m` (with `slanCM_Data.mat`) are helper functions of the figure scripts.

## Output Files

**Inversion results supplied** (`Data_Upload/Synthetic`):

| Runs | File | Data | Static shift sampled | Forward solver |
|---|---|---|---|---|
| Run 1 | `No_Static_DL/processed_data_DL` | noise | no | EFDO |
| Run 2 | `No_Static_FD/processed_data_FD` | noise | no | FD |
| Run 3 | `Data_No_SS_Inv_Yes_SS/processed_NS_SY` | noise | yes | EFDO |
| Run 4 | `Data_SS_Inv_No_SS/processed_YS_SN` | noise + static shift | no | EFDO |
| Run 5 | `Data_SS_Inv_Yes_SS/processed_YS_SY` | noise + static shift | yes | EFDO |

**Inversion results supplied** (`Data_Upload/COPROD2`):

| File | Data | Static shift sampled | Forward solver |
|---|---|---|---|
| `processed_data_org` | original | yes | EFDO |
| `processed_data_cor` | corrected for static shift | no | EFDO |

The EFDO runs have 3 cold chains (T = 1), and 2 hot chains when static shift is sampled; the FD run has 7 cold and 2 hot chains. All settings of a run (prior bounds, temperatures, number of steps, file names) are in its variable `CData`.

**Variables in the `.mat` files:**

| File | Variables |
|---|---|
| `processed_data_*`, `processed_NS_SY`, `processed_YS_*` | `models{s}`: maps (y x z) of log10 resistivity; s = 1 mean, 2 median, 3 mode, 4 SD (5 and 6 are not used in the figures) |
| `vertical_PDF_Sy` | `rho` (2 x depth x 15000): samples of log10 resistivity at y = -40 and +40 km; `posterior_rho` (2 x depth x bin): their probability density |
| `dist_processed` | `dist_processed` (15000 x site x TE/TM): sampled static shifts, log10 of the factor on the impedance |
| `Fwd_Response` | `Data_pred.model`: 20 posterior models, one row per cell [y (km), z (km), log10 resistivity]; `Data_pred.MTdata` (20 x site x TE/TM x period): FD responses of 20 of them |
| all runs | `CData`: settings, grid (`ygrid`, `zgrid`, km) and site information |

**nRMS.** nRMS = sqrt(sum(|residual|^2/error^2)/N) over the complex impedances, with N the number of real values (twice the number of complex values). The errors are standard deviations of the complex value.

**Code version.** These results were produced with an earlier version of the code. The code in `Inversion_Code` has been modified since (among others the sampler and what is stored per iteration), so a new run is not expected to reproduce the results exactly.

## Notes on the Inversion Workflow

The full workflow released here consists of:

1. Building the true and starting models, the site layout and synthetic data (`create_data_model`), or loading field data.
2. Parametrising the resistivity model with a variable number of cells.
3. Sampling the posterior with trans-dimensional MCMC and parallel tempering (`Bayesian_Run`).
4. Computing the forward response of each proposed model with EFDO or the FD solver.
5. Optionally sampling static-shift factors for TE and TM at each site.
6. Processing the chains into posterior statistics: mean, median, mode, SD, vertical PDFs, nRMS and static-shift distributions (`P0_process_chains`).
7. Plotting the results and computing FD responses of posterior models.

The method, all parameters and the file formats are described in `Manual/TransD2D_User_Manual.pdf`.

## Citation

If you use this code or data, please cite the associated manuscript:

```text
[Authors].
[Paper title].
[Journal], [Year]. DOI: [DOI]
```
