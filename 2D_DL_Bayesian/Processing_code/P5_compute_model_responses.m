% P5_compute_model_responses.m  (2D_DL_Bayesian, isotropic models)
% Forward responses of models picked at random from the cold chains
% (n_models per chain, after the burn-in), e.g. to plot the spread of the
% predicted data against the observed data, or to check the EFDO surrogate
% against the finite-difference (FD) solver on posterior models.
%
% fwd_method:
%   'FD'   : finite-difference solver on the inversion mesh (M1 of the run)
%   'DL'   : EFDO surrogate, as in the inversion (needs the Python
%            environment of Bayesian_Run.m)
%   'both' : both; their difference shows the surrogate error
% The response used by the chain gives back the chain's nRMS (.rms_check
% equals .rms): DL for a run with CData.DL_based_FWD = true, FD otherwise.
%
% Output (out_file) Data_pred with, for every model k:
%   .FD / .DL         one struct per computed method:
%        .MTdata(k,:,:,:)    response (nobs x ncomp x nfreq), no static shift
%        .MTdata_st(k,:,:,:) with the model's sampled static shift (only if
%                            CData.static_bayesian; what the likelihood uses)
%        .rms_check(k)       nRMS of this response (with sigma and static)
%   .model{k}         Voronoi nuclei [y(km) z(km) log10 rho]
%   .model_raw{k}     same in the sampler's units (z as log10(z in m) if
%                     CData.logdomain), as passed to Fwd_response
%   .rms(k)           nRMS stored in the chain
%   .static{k}, .sigma(k,:)   sampled static shift / noise factors (if sampled)
%   .file{k}, .chain(k), .step(k), .row(k)   where the model comes from
%   .move(k)          proposal type of the iteration
% plus CData, M1, dobs of the run.

clc; clear; close all
global EFDO        % EFDO surrogate module, used by Fwd_response.m

% ------------------------------------------------------------------------
% Settings
% ------------------------------------------------------------------------
bayes_folder  = fullfile(fileparts(mfilename('fullpath')), '..', 'Inversion_Code');
chain_folder  = bayes_folder;        % folder of the chain files
suffix        = 'MT_TD_Chain_';      % chain file prefix
steps_discard = 20;                  % burn-in, in STEPS of the sampler
n_models      = 10;                  % models picked from every cold chain
fwd_method    = 'FD';                % 'FD', 'DL' or 'both'
seed          = 1;                   % random seed ([] = rng('shuffle'))
out_file      = 'P5_model_responses.mat';

% ------------------------------------------------------------------------
% Set up
% ------------------------------------------------------------------------
addpath(fullfile(bayes_folder, '2D_MT'));
if isempty(seed), rng('shuffle'); else, rng(seed); end
methods = upper(fwd_method);
if strcmp(methods, 'BOTH'), methods = {'FD', 'DL'}; else, methods = {methods}; end
if ~all(ismember(methods, {'FD', 'DL'}))
    error('fwd_method must be ''FD'', ''DL'' or ''both''.');
end

files = dir(fullfile(chain_folder, [suffix '*.mat']));
if isempty(files), error('No chain files %s*.mat in %s', suffix, chain_folder); end
files = sort({files.name});
S = load(fullfile(chain_folder, files{1}), 'CData', 'M1', 'dobs');
CData = S.CData;  M1 = S.M1;  dobs = S.dobs;  M2 = [];  Para = [];
if ~strcmpi(CData.inversion_method, 'MT')
    error('Only inversion_method = ''MT'' is handled.');
end
fprintf('Chain run with the %s forward solver\n', ternary(CData.DL_based_FWD, 'EFDO (DL)', 'FD'));

% CData for each method
C = struct();
if ismember('FD', methods)
    CF = CData;  CF.DL_based_FWD = false;
    CF = ParameterCell(M1, CF, 'MT');        % full inversion grid (the DL run overwrote it)
    CF = InterpolantMatrix_TE(M1, CF);
    CF = InterpolantMatrix_TM(M1, CF);
    CF.M1DTE = matrix_1D(M1, 'TE');
    CF.M2DTE = matrix_2D(M1, 'TE');
    [CF.Yq, CF.Zq] = ndgrid(CF.yind, CF.zind);
    C.FD = CF;
end
if ismember('DL', methods)
    if ~CData.DL_based_FWD
        error('fwd_method ''DL'' needs a chain run with the EFDO grid (CData.DL_based_FWD = true).');
    end
    if isempty(EFDO)
        addpath(bayes_folder);
        fprintf('loading EFDO network ....... ');
        EFDO = load_EFDO();
        fprintf('done\n');
    end
    CD = CData;
    [CD.Yq, CD.Zq] = ndgrid(CD.yind, CD.zind);
    C.DL = CD;
end

% ------------------------------------------------------------------------
% Pick the models and compute the responses
% ------------------------------------------------------------------------
k = 0;
Data_pred = struct();
tic
for f = 1:numel(files)
    L = load(fullfile(chain_folder, files{f}), 'samples');
    samples = L.samples;
    nst = numel(samples);
    if abs(samples(1).temperature - 1) > 1e-12, continue; end   % cold chains only
    if isfield(samples, 'model_last_only') && any([samples.model_last_only])
        continue
    end
    if nst <= steps_discard
        fprintf('%s: only %d steps (<= burn-in %d), skipped\n', files{f}, nst, steps_discard);
        continue
    end
    % all rows after the burn-in: [step row]
    nrow = arrayfun(@(s) numel(s.ncells), samples);
    st = repelem((1:nst)', nrow);
    rw = cell2mat(arrayfun(@(n) (1:n)', nrow, 'UniformOutput', false));
    pool = find(st > steps_discard);
    pick = sort(pool(randperm(numel(pool), min(n_models, numel(pool)))));
    fprintf('%s: %d models from %d rows after the burn-in\n', files{f}, numel(pick), numel(pool));

    for p = pick'
        s = samples(st(p));  r = rw(p);
        n = s.ncells(r);
        m = double(reshape(s.model(r,1:n,:), n, []));   % stored as single
        if isempty(s.sigma)
            sigma = ones(CData.number_of_datasets, 1);
        else
            sigma = double(s.sigma(r,:))';
        end
        if CData.static_bayesian && ~isempty(s.static)
            static = double(reshape(s.static(r,:,:), [], 2));
        else
            static = zeros(CData.MT.nobs, 2);
        end

        k = k + 1;
        for im = 1:numel(methods)
            mt = methods{im};  Cm = C.(mt);
            dHat = Fwd_response(M1, M2, m, Para, Cm);
            noise = estimate_noise(Cm, sigma);
            [~, nrms] = Residual(dobs, dHat, noise, static, Cm);
            Data_pred.(mt).MTdata(k,:,:,:) = dHat.MT.data;
            if CData.static_bayesian
                Data_pred.(mt).MTdata_st(k,:,:,:) = apply_static(dHat.MT.data, static, Cm);
            end
            Data_pred.(mt).rms_check(k,1) = nrms(1);
        end

        mk = m;
        if CData.logdomain, mk(:,2) = 10.^m(:,2)/1000; end   % depth in km
        Data_pred.model{k}     = mk;
        Data_pred.model_raw{k} = m;
        Data_pred.rms(k,1)     = s.misfit(r);
        if ~isempty(s.sigma), Data_pred.sigma(k,:) = sigma'; end
        if CData.static_bayesian, Data_pred.static{k} = static; end
        Data_pred.file{k}  = files{f};
        Data_pred.chain(k,1) = f;
        Data_pred.step(k,1)  = st(p);
        Data_pred.row(k,1)   = r;
        Data_pred.move(k,1)  = s.step(r);
        msg = sprintf('%s step %4d row %5d: nRMS chain %.4f', files{f}, st(p), r, s.misfit(r));
        for im = 1:numel(methods)
            msg = [msg sprintf(', %s %.4f', methods{im}, Data_pred.(methods{im}).rms_check(k))]; %#ok<AGROW>
        end
        fprintf('%s\n', msg);
    end
end
if k == 0, error('No models picked: no cold chain longer than the burn-in.'); end
fprintf('%d models, %.1f s\n', k, toc);

% summary
used = ternary(CData.DL_based_FWD, 'DL', 'FD');
if isfield(Data_pred, used)
    fprintf('%s (solver of the run): max |nRMS - chain nRMS| = %.2e\n', used, ...
        max(abs(Data_pred.(used).rms_check - Data_pred.rms)));
end
if all(isfield(Data_pred, {'FD', 'DL'}))
    a = Data_pred.FD.MTdata(:,:,1:2,:);  b = Data_pred.DL.MTdata(:,:,1:2,:);
    fprintf('DL vs FD: median |Z_DL - Z_FD|/|Z_FD| = %.3f, nRMS FD - DL: mean %.3f, max %.3f\n', ...
        median(abs(b(:)-a(:)) ./ abs(a(:)), 'omitnan'), ...
        mean(Data_pred.FD.rms_check - Data_pred.DL.rms_check), ...
        max(abs(Data_pred.FD.rms_check - Data_pred.DL.rms_check)));
end

settings = struct('steps_discard', steps_discard, 'n_models', n_models, ...
    'fwd_method', fwd_method, 'seed', seed, 'files', {files});
save(out_file, 'Data_pred', 'settings', 'CData', 'M1', 'dobs', '-v7.3');
fprintf('Saved %s\n', out_file);

% ------------------------------------------------------------------------
function d = apply_static(d, static, CData)
% static shift as applied in Residual.m
if CData.MT.datatype_complex
    s = 10.^static;
    for j = 1:size(d, 3)
        d(:,1,j) = d(:,1,j) .* s(:,1);
        d(:,2,j) = d(:,2,j) .* s(:,2);
    end
else
    for j = 1:size(d, 3)
        d(:,1,j) = d(:,1,j) + static(:,1);
        d(:,3,j) = d(:,3,j) + static(:,2);
    end
end
end

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end
