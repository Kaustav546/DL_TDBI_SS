% CREATE_MT_ARRAY_DATA  Write the site / period layout of the survey as a
% data file (TE and TM impedance blocks) in the format read by
% Read_Data_MT.m. The impedance values are placeholders (1 + 0i, error 1);
% Fwd2DMT.m reads this file, computes the responses at these sites and
% periods, and writes the synthetic data files.
%
% The EFDO surrogate predicts the response at FIXED sites and periods: the
% 64 sites y = -126 ... 126 km every 4 km (CData.MT.cord.ymain in
% Bayesian_Run.m) and the 32 periods below. Keep these defaults for data
% inverted with CData.DL_based_FWD = true (other sites need
% CData.interpolation_required = true; other periods are not possible).
% With the FD solver any sites and periods can be used.
%
% Site positions use the origin of the model files (mesh centred on y = 0).
%
% Run order: Make_2D_model_iso -> Create_MT_array_data -> Fwd2DMT

clc; clear; close all;

%% ------------------------------- settings ------------------------------
array_file = 'MT_array.dat';

% sites along the profile (m): the EFDO sites
y_sites = -126000 : 4000 : 126000;

% periods (s): the 32 EFDO periods. For the FD solver only, e.g.
%   T = logspace(-2, 3, 16);
T = [4.167e-2 5.556e-2 8.333e-2 1.111e-1 1.667e-1 2.222e-1 3.333e-1 4.444e-1 ...
     6.667e-1 8.889e-1 1.333    1.778    2.667    3.556    5.333    7.111 ...
     1.067e1  1.422e1  2.133e1  2.844e1  4.267e1  5.689e1  8.533e1  1.138e2 ...
     1.707e2  2.276e2  3.413e2  4.551e2  6.827e2  9.102e2  1.365e3  1.820e3];

% modes to include: 'TE', 'TM' or 'TE+TM'
modes = 'TE+TM';

% error index (column 12): data with the same index share one noise
% factor when CData.hiercal_bayesian = true. Use 1..N without gaps
% (the inversion uses noise factor j for index j); Fwd2DMT.m renumbers
% the indices of the modes it writes to 1..N, e.g. TM-only data get 1.
errindx_TE = 1;
errindx_TM = 2;

%% -------------------------------- write --------------------------------
nobs = numel(y_sites);  nfreq = numel(T);

Z = complex(ones(nobs, 2, nfreq), 0);          % placeholder, must be non-zero
err = ones(nobs, 2, nfreq);
eid = ones(nobs, 2, nfreq);
eid(:,1,:) = errindx_TE;  eid(:,2,:) = errindx_TM;

write_data_MT(array_file, T, y_sites, Z, err, eid, 'MT array (placeholder values)', modes);

fprintf('Written %s (%s): %d sites (%.1f to %.1f km, spacing %.2f km), %d periods (%.3g to %.3g s)\n', ...
    array_file, modes, nobs, min(y_sites)/1e3, max(y_sites)/1e3, median(diff(y_sites))/1e3, ...
    nfreq, T(1), T(end));
