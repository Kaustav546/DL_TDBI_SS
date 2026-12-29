function [model_m0, model_LF0, data_sigma, dHat0, data_static, ...
    results_all, CData, nsteps_done] = initialise_chain(CData)
% Start every chain fresh from the prior, or resume every chain from its
% saved file. Mixing the two is refused: the main loop uses one
% nsteps_done for all chains, and a fresh chain would make it discard the
% chains that were loaded.
model_m0 = cell(CData.nChains,1);    model_LF0 = cell(CData.nChains,1);
data_sigma = cell(CData.nChains,1);  dHat0 = cell(CData.nChains,1);
data_static = cell(CData.nChains,1);
results_all = [];                    nsteps_done = 0;   % fresh run: caller clears it

% Number of datasets for the error hyperparameter. Computed here for both
% fresh and resumed runs, from the data read in this session.
CData.DC_datasets = 0;      CData.MT_datasets = 0;
if strcmpi(CData.inversion_method, 'MT') || strcmpi(CData.inversion_method, 'MT_DC')
    indx = find(CData.MT.errindx(:)~=0);
    CData.MT_datasets = length(unique(CData.MT.errindx(indx)));
end
if strcmpi(CData.inversion_method, 'DC') || strcmpi(CData.inversion_method, 'MT_DC')
    indx = find(CData.DC.errindx(:)~=0);
    CData.DC_datasets = length(unique(CData.DC.errindx(indx)));
end
CData.number_of_datasets = CData.MT_datasets+CData.DC_datasets;

% See which chain files exist
filenames = cell(CData.nChains,1);
file_exists = false(CData.nChains,1);
for ic = 1:CData.nChains
    filenames{ic} = chain_filename(CData, ic);
    file_exists(ic) = exist(filenames{ic},'file') == 2;
end

if any(file_exists) && ~all(file_exists)
    error(['Only chain(s) %s have a saved file. Either restore the missing ', ...
        'chain files or move all chain files out of the working folder to ', ...
        'start fresh.'], mat2str(find(file_exists)'));
end

if all(file_exists)
    % ---------------- resume all chains ----------------
    loaded = cell(CData.nChains,1);
    nsteps_chain = zeros(CData.nChains,1);
    for ic = 1:CData.nChains
        try
            % load only the samples: a plain load() would also overwrite
            % CData (and M1, dobs, is) with the values saved earlier
            S = load(filenames{ic}, 'samples');
        catch ME
            error('Could not read %s (%s). Restore or remove it before restarting.', ...
                filenames{ic}, ME.message);
        end
        if ~isfield(S, 'samples') || isempty(S.samples)
            error('%s holds no samples. Restore or remove it before restarting.', ...
                filenames{ic});
        end
        loaded{ic} = S.samples;
        nsteps_chain(ic) = length(S.samples);
        fprintf('%s %d (%d steps)\n','Loading chain no ..', ic, nsteps_chain(ic));
    end
    if any(nsteps_chain ~= nsteps_chain(1))
        error('Saved chains have different numbers of steps: %s.', ...
            mat2str(nsteps_chain'));
    end
    nsteps_done = nsteps_chain(1);

    for ic = 1:CData.nChains
        samples = add_missing_fields(loaded{ic}, filenames{ic});
        last = samples(1,nsteps_done);
        npar = last.ncells(end);
        model_m0{ic} = reshape(last.model(end,1:npar,:), npar, 3);
        model_LF0{ic} = last.like(end);
        if CData.hiercal_bayesian
            if isempty(last.sigma)
                error('%s was saved without noise hyperparameters; set hiercal_bayesian = false or start fresh.', filenames{ic});
            end
            data_sigma{ic} = last.sigma(end,:)';
        else
            data_sigma{ic} = ones(CData.number_of_datasets,1);
        end
        if CData.static_bayesian
            if isempty(last.static)
                error('%s was saved without static shifts; set static_bayesian = false or start fresh.', filenames{ic});
            end
            data_static{ic} = reshape(last.static(end,:,:), [], 2);
        else
            data_static{ic} = log10((2-0.5)*rand(CData.MT.nobs,2)+0.5);
        end
        % copy the stored results so that new steps are appended to them
        % (row 1 creates the struct array with the right fields)
        if ic == 1
            results_all = samples(1,1:nsteps_done);
        else
            results_all(ic,1:nsteps_done) = samples(1,1:nsteps_done);
        end
    end
else
    % ---------------- fresh run for all chains ----------------
    for ic = 1:CData.nChains
        % initialise model from the prior
        npar = CData.minnodes + randi([5 10],1);
        z = CData.min_z + (CData.max_z-CData.min_z)*rand(npar,1);
        y = CData.min_y + (CData.max_y-CData.min_y)*rand(npar,1);
        r = log10(100)*ones(npar,1);

        model_m0{ic} = [y z r];        model_LF0{ic} = [];
        % In case of joint first MT and then DC
        data_sigma{ic} = ones(CData.number_of_datasets,1);
        data_static{ic} = log10((2-0.5)*rand(CData.MT.nobs,2)+0.5);
    end
end
end

function filename = chain_filename(CData, ic)
if strcmpi(CData.inversion_method, 'MT')
    filename = ['MT_TD_Chain_',sprintf('%03d',ic),'.mat'];
elseif strcmpi(CData.inversion_method, 'DC')
    filename = ['DC_TD_Chain_',sprintf('%03d',ic),'.mat'];
elseif strcmpi(CData.inversion_method, 'MT_DC')
    filename = ['MT_DC_TD_Chain_',sprintf('%03d',ic),'.mat'];
end
end

function samples = add_missing_fields(samples, filename)
% Chain files of the older sampler stored only the accepted models (with
% or without weights). Those steps cannot be mixed with the per-iteration
% storage of the current sampler, and starting fresh would overwrite the
% files, so the run is stopped.
if ~isfield(samples, 'accepted')
    error(['%s was written by an older sampler (accepted models only). ', ...
        'Move or rename the old chain files before running.'], filename);
end
% Struct arrays need identical field order; Bay_hier_static returns its
% fields in alphabetical order too.
samples = orderfields(samples);
end
