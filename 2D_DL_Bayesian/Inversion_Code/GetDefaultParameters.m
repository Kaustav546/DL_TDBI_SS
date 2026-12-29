function CData = GetDefaultParameters(CData)
% GETDEFAULTPARAMETERS  All user settings of the 2D transdimensional MT
% inversion with the EFDO deep-learning surrogate (isotropic Voronoi cells,
% optional static shift and noise factors).
%
% Sections:
%   1. Chains and parallel tempering
%   2. Run length and storage
%   3. Forward model and inversion options (switches)
%   4. Prior bounds
%   5. Proposal probabilities (which move is tried)
%   6. Proposal step sizes (how far a move goes)
%   7. Noise (hierarchical) and static shift
%   8. Derived values and fixed constants  (normally not edited)
%   9. Not used by the MT inversion (kept for the DC / older code)
%
% Lengths are given in metres in section 4; they are converted to km (y)
% and log10(m) (z) in section 8. Resistivities are in ohm-m and are
% sampled as log10(rho). Delayed rejection is always on in this code.

if nargin < 1
    CData = [];
end

%% ======================================================================
%  1. Chains and parallel tempering
%  ======================================================================
% One entry per chain. Chains with T = 1 are the posterior (cold) chains;
% chains with T > 1 are hot chains used only for swaps.
% CData.temperature = [ones(1,6) logspace(0, log10(20), 4)];
% CData.temperature = [1 1 1 10 20];
CData.temperature = [1];

% Swap scheme between temperatures (swap_temperatures.m):
%   0 = random cold-hot pairs (nchain_for_PT pairs per step)
%   1 = all pairs, in random order
%   2 = nearest temperature
CData.jumptype = 0;

%% ======================================================================
%  2. Run length and storage
%  ======================================================================
% nsteps   : number of steps (log line and chain-file record per step)
% nsamples : iterations per step. Every iteration is stored, accepted or
%            not (a rejection repeats the current model), so one chain
%            has nsteps*nsamples samples.
CData.nsteps   = 300;
CData.nsamples = 100;

%% ======================================================================
%  3. Forward model and inversion options (switches)
%  ======================================================================
CData.DL_based_FWD           = true;    % true: EFDO surrogate; false: finite-difference solver
CData.interpolation_required = false;   % surrogate only: interpolate the response from its
                                        % fixed 64 sites (4 km spacing) to the data sites
CData.mapping_method  = 'interp';       % Voronoi model -> mesh: 'vornoni' (nearest nucleus)
                                        % or 'interp' (interpolation, fixed corner points)
CData.static_bayesian  = false;         % sample static shifts (TE and TM per site)
CData.hiercal_bayesian = false;         % sample noise factors (hierarchical Bayes)
CData.logdomain        = true;          % sample depth z as log10(z)

%% ======================================================================
%  4. Prior bounds (uniform priors)
%  ======================================================================
% Number of Voronoi cells
CData.minnodes = 5;
CData.maxnodes = 50;

% Position of the nuclei (m). With logdomain = true the depth range used is
% log10(100 m) to log10(max_z).
CData.min_y = -140000;          CData.max_y = 140000;
CData.min_z = 0;                CData.max_z = 150000;

% Resistivity (ohm-m); sampled as log10(rho)
CData.resmin = 1.0E-01;         CData.resmax = 1.0E+05;

% Static shift (log10 of the factor); used if static_bayesian = true
CData.min_st = log10(0.01);     CData.max_st = log10(100);

%% ======================================================================
%  5. Proposal probabilities (cumulative, last entry = 1)
%  ======================================================================
% Birth and death must have equal probability (no correction term in the
% acceptance ratio).
% Neither noise nor static sampled: one draw every iteration among
%   [birth death move rho]  = 0.3 0.3 0.2 0.2
CData.proposal_bdmsn = [0.3 0.6 0.8 1];
% Noise and/or static sampled: even iterations choose among
%   [birth death move]      = 0.3 0.3 0.4
CData.proposal_bdm   = [0.3 0.6 1];
% ... odd iterations choose among [rho  noise-or-static]
CData.proposal_cn    = [0.5 1];
% ... or, with both noise and static, among [rho noise static]
CData.proposal_cns   = [0.33 0.66 1];

%% ======================================================================
%  6. Proposal step sizes
%  ======================================================================
% Each vector has one value per chain: cold chains (T = 1) first, then the
% hot chains (linspace from the cold value to a larger one).
% Tune on the cold chains: aim at 20-40 % first-stage acceptance ("1st" in
% the log). Too low -> smaller steps; too high -> larger steps.
nT1  = sum(CData.temperature == 1);     % cold chains
nHot = numel(CData.temperature) - nT1;  % hot chains

% Birth: 1 = new cell's rho drawn from the prior; 0 = Gaussian around the
% value of the nearest cell, with SD sigma_rho
CData.kernel = 1;

% Resistivity change: SD in log10(rho)
CData.sigma_rho         = [0.2*ones(1,nT1) linspace(0.2, 0.3, nHot)];
CData.sigma_rho_delayed = CData.sigma_rho/4;      % delayed-rejection try

% Cell move: SD as % of the prior range (cell_move.m)
%   y: 1 -> 1 % of (max_y - min_y)       (2.8 km for +-140 km)
%   z: 1 -> 1 % of the log10 depth range (about 7.6 % of the depth)
CData.sigma_loc_y         = [1*ones(1,nT1) linspace(1, 5, nHot)];
CData.sigma_loc_y_delayed = CData.sigma_loc_y/4;
CData.sigma_loc_z         = [1*ones(1,nT1) linspace(1, 2, nHot)];
CData.sigma_loc_z_delayed = CData.sigma_loc_z/4;

%% ======================================================================
%  7. Noise (hierarchical) and static shift
%  ======================================================================
% Noise factor that multiplies the data errors (hiercal_bayesian = true)
CData.sigma_noise_min = 0.05;   CData.sigma_noise_max = 20;   % prior bounds
CData.sigma_noise     = 0.002;                                % step SD

% Static shift step: SD as % of (max_st - min_st), one value per chain.
% Hot chains start at the cold value and grow with temperature.
CData.sigma_st = [0.5*ones(1,nT1) linspace(0.5, 1, nHot)];

%% ======================================================================
%  8. Derived values and fixed constants  (normally not edited)
%  ======================================================================
CData.nChains      = numel(CData.temperature);
CData.nChains_atT1 = nT1;                         % chains at T = 1
CData.nChains_atoT = nHot;                        % chains at T > 1
% cold-hot pairs tried per step (jumptype = 0)
CData.nchain_for_PT = min(nT1, nHot);

% Units used by the sampler: y in km, z in log10(m) or km, rho in log10
CData.scale = 1000;                               % m -> km
if CData.logdomain
    CData.min_z = log10(100);
    CData.max_z = log10(CData.max_z);
else
    CData.min_z = 0;
    CData.min_z = CData.min_z/CData.scale;
    CData.max_z = CData.max_z/CData.scale;
end
CData.min_y = CData.min_y/CData.scale;
CData.max_y = CData.max_y/CData.scale;
CData.min_res_log = log10(CData.resmin);
CData.max_res_log = log10(CData.resmax);

CData.eps = 1.0E-09;          % likelihoods with |like| < eps are treated as failed

% Forward modelling
CData.rho    = 'log10';       % finite-difference solver: model values are log10(rho)
CData.itotal = 1;             % total-field formulation (ReadModel_MT)
CData.AirReg = 1.0E+8;        % resistivity of air (ohm-m)
CData.nzAir  = 7;             % number of air cells
CData.nzAirn = CData.nzAir - 1;
CData.mu0    = 4*pi*1.0E-07;  % magnetic permeability of free space
CData.MT.mu0 = CData.mu0;
CData.R2D    = 180.0/pi;      % radian -> degree
CData.D2R    = pi/180.0;      % degree -> radian
CData.iprintlevel = 0;        % extra printing in the command window

%% ======================================================================
%  9. Not used by the MT inversion (kept for the DC / older code)
%  ======================================================================
CData.DC_sigma_noise_min = 0.05;   CData.DC_sigma_noise_max = 20;
CData.DC_sigma_noise     = 0.002;
CData.mappingtype = 1;        % old mapping switch (0 Voronoi, 1 scatteredInterpolant, 2 dsearchn)
CData.lambdamin   = 1.0E-6;   % Occam regularisation (deterministic inversion)
CData.ictrl       = 2;        % Occam roughness operator
CData.inv_par     = ' ';
CData.r0          = 2.0e-01;  % DC: electrode shift off mesh nodes
end
