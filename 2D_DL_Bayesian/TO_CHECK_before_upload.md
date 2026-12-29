# To check before upload

Private working note. **Delete this file before uploading the folder.**

## 1. Missing files (most important)

- [ ] `Data_Upload\Synthetic\No_Static_DL\processed_models.mat` and
      `Data_Upload\Synthetic\No_Static_FD\processed_models.mat`.
      **Figure 12 cannot be made without them**, and Figure 11 stops because it
      reads `CData` from the first one. Not found elsewhere on drive D.
      Figure 12 needs only `nrms_processed` and `cell_processed`; Figure 11 only `CData`.
- [ ] After adding them: rerun Figures 11 and 12, and remove the "Not included"
      note in section 3 of `README.md`
- [ ] `4_block_data_Z_64_stat_Stat.dat` (static-shifted data, Figures 14, 17, 18).
      A copy is in `D:\Bayesian_Deep_Learning\4blk`
- [ ] COPROD2 data. Names in the results: `C_full_Org_Koustav_250km_edited_F.dat`
      (copy in `D:\B_aniso_static_work\iso_static_work`) and
      `C_full_Cor_Koustav_250km_edited.dat` (only a version ending in `_F` found there)
- [ ] COPROD2 mesh `DL_model_revised_500.dat` (copy in the same folder) and the
      mesh of the FD run `DL_model.dat` (not found)
- [ ] Nothing supplied for Figures 1 to 8
- [ ] Update `README.md` section 4 for every file added

## 2. Figure 13: which run do the predictions come from?

- [ ] `No_Static_FD\Fwd_Response.mat` does not look like the FD run:
  - It holds 60 models. Their FD nRMS is 1.08 to 2.01 (mean 1.37), but Figure 12b
    shows the FD run at about 0.9 to 1.4, mostly near 1.0
  - 60 models = 3 x 20 fits the 3 cold chains of the DL run; the FD run has 7
  - So these are probably **FD responses of models sampled with the DL solver**.
    Check the caption and the folder
- [ ] Only 20 of the 60 responses are kept, all with nRMS below 1.29: the
      better-fitting models. If the caption says "random posterior models",
      correct it or use all 60
- [ ] If they are DL models: their FD misfit (mean 1.37) is clearly higher than
      the DL misfit in Figure 12a (about 1.0 to 1.3). The surrogate error is then
      not small compared with the 3 % data error

## 3. Misfit level

- [ ] The true model gives nRMS 0.69 and ModEM 0.88, but the posterior samples lie near
      1.0 to 1.1 (Figure 12). Smooth interpolation between cells and the
      surrogate error can explain part of it. In the 2D_TransD results the old
      code also showed cold chains accepting large misfit increases. This could
      not be checked here, because no chains are supplied
- [ ] Rerun the no-static case with the current code and compare nRMS, number of
      cells and maps with Figures 9 and 12. Settings of the old DL run:
      `temperature = [1 1 1]`, `nsteps = 250`, `nsamples = 2000`,
      `min_y = -130000`, `max_y = 130000`, `max_z = 70000`, `minnodes = 10`,
      `maxnodes = 100`, `kernel = 0`, `mapping_method = 'interp'`.
      The old code stored accepted models only, so use more steps now

## 4. Files

- [ ] `TrainDataSet.mat` is 3.7 GB: upload it, or leave it out? The inversion is
      written to run without it, using `EFDO_normalizers.pt`
- [ ] `Processing_code\MT_TD_Chain_001.mat` and the `.png` files are from a short
      test, not results. Remove them?
- [ ] `Inversion_Code\Unused_functions` and `create_data_model\old`: remove?
      (`Unused_functions\GetDefaultParameters.m` is empty)
- [ ] Licence and credit of code by others: EFDO, `slanCM`, `tight_subplot`
- [ ] Names: `Figure_10.m` saves `4blk_models_S2.jpg`; the data file
      `4_block_data_Z_64_stat.dat` has no static shift

## 5. README

- [ ] Fill in the paper title, authors, DOI, licence and contact

## 6. Not tested

- [ ] Everything that uses the EFDO surrogate (no PyTorch on this computer): the
      inversion with `DL_based_FWD = true` and `P5` with `'DL'` or `'both'`.
      Run `Bayesian_Run` for a few steps on the computer with PyTorch
- [ ] Only very short FD inversions were run (2 to 3 steps of 8 samples)
