% P0_process_chains.m  (2D_DL_Bayesian, isotropic models)
% Process the rjMCMC chains into posterior statistics on a regular grid.
%
% Every chain is thinned by ITERATION (keep the model the chain is in every
% 'thin' iterations). The current Bay_hier_static stores one row per
% iteration (a rejection repeats the current model), so this is plain
% thinning of the rows. Chain files of the older sampler (accepted models
% with weights) are still processed through their weights. Only chains at
% temperature 1 are used for the posterior.
%
% Every kept model is mapped onto the grid with the same rule as the
% forward calculation (CData.mapping_method: 'vornoni' = nearest nucleus,
% 'interp' = natural-neighbour with the 100 ohm-m corner points), and a
% histogram of log10(rho) is accumulated in every grid cell.
%
% Output (mat files, in the current folder):
%   P_convergence.mat : misfit / likelihood / ncells vs iteration, all chains
%   P_posterior.mat   : grid, histograms, statistics, ncells / nRMS samples
clc; clear; close all

% ------------------------------------------------------------------------
% Settings
% ------------------------------------------------------------------------
chain_folder  = fullfile(fileparts(mfilename('fullpath')), '..', 'Inversion_Code');
suffix        = 'MT_TD_Chain_';      % chain file prefix
steps_discard = 20;                  % burn-in, in STEPS of the sampler
thin          = 10;                  % thinning, in ITERATIONS
y_interval    = 2.0;                 % grid spacing in y (km)
z_interval    = 1.0;                 % grid spacing in z (km)
y_lim         = [];                  % [ymin ymax] of the grid (km), [] = prior
z_max         = 100;                 % max depth of the grid (km), [] = prior max
rho_interval  = 0.05;                % bin width of log10(rho)
credible      = [0.05 0.95];         % credible interval limits
out_convergence = 'P_convergence.mat';
out_posterior   = 'P_posterior.mat';

% ------------------------------------------------------------------------
% Find the chain files
% ------------------------------------------------------------------------
files = dir(fullfile(chain_folder, [suffix '*.mat']));
if isempty(files)
    error('No chain files %s*.mat in %s', suffix, chain_folder);
end
files = sort({files.name});
nfiles = numel(files);

S = load(fullfile(chain_folder, files{1}), 'CData', 'M1', 'dobs');
CData = S.CData;   M1 = S.M1;   dobs = S.dobs;

% grid (km)
if isempty(y_lim), y_lim = [CData.min_y CData.max_y]; end
if isempty(z_max)
    if CData.logdomain, z_max = 10^CData.max_z/1000; else, z_max = CData.max_z; end
end
ygrid = y_lim(1) : y_interval : y_lim(2);
zgrid = 0 : z_interval : z_max;
ygrid_half = ygrid(1:end-1) + 0.5*diff(ygrid);
zgrid_half = zgrid(1:end-1) + 0.5*diff(zgrid);
ny = numel(ygrid_half);   nz = numel(zgrid_half);   npix = ny*nz;
[Yq, Zq] = ndgrid(ygrid_half, zgrid_half);

% corner points of the 'interp' mapping (as in Fwd_response), in km
corners = [M1.y(1) 0; M1.y(end) 0; M1.y(1) M1.z(end); M1.y(end) M1.z(end)]/1000;
rho_corner = log10(100);

edges = CData.min_res_log : rho_interval : CData.max_res_log;
nbins = numel(edges) - 1;
H   = zeros(npix, nbins, 'uint32');
M1s = zeros(npix,1);  M2s = zeros(npix,1);  M3s = zeros(npix,1);

conv = struct('file',{},'temperature',{},'iteration',{},'misfit',{}, ...
              'like',{},'ncells',{},'burnin_iteration',{});
post_ncells = [];  post_misfit = [];  post_chain = [];
post_sigma = [];   post_static = [];
nsamp = 0;

% ------------------------------------------------------------------------
% Loop over the chains
% ------------------------------------------------------------------------
for f = 1:nfiles
    try
        L = load(fullfile(chain_folder, files{f}), 'samples');
    catch
        fprintf('Corrupt file %s, skipped\n', files{f});  continue
    end
    samples = L.samples;
    nst = numel(samples);
    T = samples(1).temperature;
    % iterations covered by every stored row: 1 for the current sampler
    % (one row per iteration), the stored weight for the older sampler
    if isfield(samples, 'accepted')
        w = ones(numel(vertcat(samples.ncells)), 1);
    elseif isfield(samples, 'weight') && ~any(arrayfun(@(s) isempty(s.weight), samples))
        w = vertcat(samples.weight);
    else
        fprintf('%s: steps without weights (older format), skipped\n', files{f});
        continue
    end

    % all rows of the chain, in order, with their step and row index
    mis = vertcat(samples.misfit);   lik = vertcat(samples.like);
    nc = vertcat(samples.ncells);
    nrow = arrayfun(@(s) numel(s.ncells), samples);
    step_index = repelem((1:nst)', nrow);
    row_index  = cell2mat(arrayfun(@(n) (1:n)', nrow, 'UniformOutput', false));

    ends = cumsum(w);                     % last iteration spent in each row
    keep = w > 0;                         % zero-weight rows are repeated later
    it_start = ends - w + 1;              % first iteration of each row
    burnin_iter = sum([samples(1:min(steps_discard,nst)).iterations]);
    conv(end+1) = struct('file', files{f}, 'temperature', T, ...
        'iteration', it_start(keep), 'misfit', mis(keep), 'like', lik(keep), ...
        'ncells', nc(keep), 'burnin_iteration', burnin_iter); %#ok<SAGROW>

    if abs(T-1) > 1e-12 || nst <= steps_discard
        if abs(T-1) <= 1e-12
            fprintf('%s: only %d steps (<= burn-in %d), skipped\n', files{f}, nst, steps_discard);
        end
        continue
    end
    fprintf('Processing %s (T = 1, %d steps, %d iterations)\n', files{f}, nst, ends(end));

    % thinning by iteration: the row the chain is in at every thin-th
    % iteration after the burn-in (row r covers iterations ends(r-1)+1..ends(r))
    targets = (burnin_iter + thin) : thin : ends(end);
    sel = discretize(targets, [0; ends], 'IncludedEdge', 'right');
    sel = sel(:);
    nkeep = numel(sel);

    for t = 1:nkeep
        s = samples(step_index(sel(t)));   r = row_index(sel(t));
        n = s.ncells(r);
        m = reshape(s.model(r,1:n,:), n, 3);
        y = m(:,1);
        if CData.logdomain, z = 10.^m(:,2)/1000; else, z = m(:,2); end
        if strcmpi(CData.mapping_method, 'vornoni')
            F = scatteredInterpolant(y, z, m(:,3), 'nearest', 'nearest');
        else
            F = scatteredInterpolant([y; corners(:,1)], [z; corners(:,2)], ...
                [m(:,3); rho_corner*ones(4,1)], 'natural', 'nearest');
        end
        v = F(Yq(:), Zq(:));
        b = discretize(v, edges);
        b(isnan(b)) = 1;
        H = H + uint32(accumarray([(1:npix)' b], 1, [npix nbins]));
        M1s = M1s + v;   M2s = M2s + v.^2;   M3s = M3s + v.^3;
    end
    nsamp = nsamp + nkeep;
    post_ncells = [post_ncells; nc(sel)];                %#ok<AGROW>
    post_misfit = [post_misfit; mis(sel)];               %#ok<AGROW>
    post_chain  = [post_chain;  f*ones(nkeep,1)];        %#ok<AGROW>
    if ~isempty(samples(1).sigma)
        for t = 1:nkeep
            post_sigma = [post_sigma; samples(step_index(sel(t))).sigma(row_index(sel(t)),:)]; %#ok<AGROW>
        end
    end
    if ~isempty(samples(1).static)
        for t = 1:nkeep
            post_static = cat(1, post_static, ...
                samples(step_index(sel(t))).static(row_index(sel(t)),:,:)); %#ok<AGROW>
        end
    end
    fprintf('   %d posterior samples (total %d)\n', nkeep, nsamp);
end
if nsamp == 0
    error('No posterior samples: no T = 1 chain longer than the burn-in.');
end

% ------------------------------------------------------------------------
% Statistics from the histograms and moments
% ------------------------------------------------------------------------
c = edges(1:end-1) + 0.5*diff(edges);
P = double(H) / nsamp;                                % npix x nbins
mu = M1s/nsamp;
va = max(M2s/nsamp - mu.^2, 0);   sd = sqrt(va);
m3 = M3s/nsamp - 3*mu.*M2s/nsamp + 2*mu.^3;
sk = m3 ./ max(sd.^3, eps);   sk(sd < 1e-12) = 0;
[~, imode] = max(P, [], 2);
cdf = cumsum(P, 2);
Pnz = P;  Pnz(Pnz == 0) = 1;

stats.name     = 'log_{10} \rho';
stats.mean     = reshape(mu, ny, nz);
stats.median   = reshape(quant_from_cdf(cdf, edges, 0.5), ny, nz);
stats.mode     = reshape(c(imode), ny, nz);
stats.sd       = reshape(sd, ny, nz);
stats.entropy  = reshape(-sum(P .* log2(Pnz), 2), ny, nz);
stats.skewness = reshape(sk, ny, nz);
stats.lower    = reshape(quant_from_cdf(cdf, edges, credible(1)), ny, nz);
stats.upper    = reshape(quant_from_cdf(cdf, edges, credible(2)), ny, nz);
stats.edges    = edges;
stats.centres  = c;

grid = struct('ygrid',ygrid,'zgrid',zgrid,'ygrid_half',ygrid_half, ...
              'zgrid_half',zgrid_half,'ny',ny,'nz',nz);
settings = struct('steps_discard',steps_discard,'thin',thin, ...
    'credible',credible,'files',{files});

fprintf('Saving %s and %s ...\n', out_convergence, out_posterior);
save(out_convergence, 'conv', 'CData', 'settings', '-v7.3');
save(out_posterior, 'stats', 'H', 'grid', 'nsamp', 'post_ncells', ...
    'post_misfit', 'post_chain', 'post_sigma', 'post_static', ...
    'CData', 'M1', 'dobs', 'settings', '-v7.3');
fprintf('Done: %d posterior samples from %d cold chains\n', nsamp, numel(unique(post_chain)));

% ------------------------------------------------------------------------
function qv = quant_from_cdf(cdf, e, p)
% quantile p for every row of a binned CDF, linear inside the bin
[npix, nb] = size(cdf);
qv = zeros(npix,1);
for i = 1:npix
    k = find(cdf(i,:) >= p, 1);
    if isempty(k), k = nb; end
    c0 = 0;  if k > 1, c0 = cdf(i,k-1); end
    dc = cdf(i,k) - c0;
    frac = 0.5;  if dc > 0, frac = (p - c0)/dc; end
    qv(i) = e(k) + frac*(e(k+1)-e(k));
end
end
