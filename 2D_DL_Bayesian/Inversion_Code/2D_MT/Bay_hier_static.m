function [samples, model_current, like_current, nrms_current, ...
    sigma_current, static_current,  data_current, prob, lerr] = Bay_hier_static...
    (model_current, like_current, sigma_current,  static_current, ...
    data_current, dobs, M1, M2, CData, ic)

% Form the TE mode matrix
if CData.DL_based_FWD == false
    for i = 1:CData.MT.NoofDataTypes
        datatype = strtrim(char(CData.MT.datatype{i}));
        if strcmpi(datatype,'TE_Impedance') || strcmpi(datatype,'TE_Rho_Phase')
            CData.M1DTE = matrix_1D(M1, 'TE');
            CData.M2DTE = matrix_2D(M1, 'TE');
        end
    end
end

% RandStream.setGlobalStream(randstrm);
temperature = CData.temperature(ic);

% lets make a copy of parameters for use
CData.sigma_rho = CData.sigma_rho(ic);
CData.sigma_rho_delayed = CData.sigma_rho_delayed(ic);

CData.sigma_loc_y = CData.sigma_loc_y(ic);
CData.sigma_loc_y_delayed = CData.sigma_loc_y_delayed(ic);
CData.sigma_loc_z = CData.sigma_loc_z(ic);
CData.sigma_loc_z_delayed = CData.sigma_loc_z_delayed(ic);
CData.sigma_st = CData.sigma_st(ic);

% create the ndgrid only once
[CData.Yq, CData.Zq] = ndgrid(CData.yind, CData.zind);

% Let us initialise the Para vector to be used for the DC FWD modelling
if strcmpi(CData.inversion_method,'DC') || strcmpi(CData.inversion_method,'MT_DC')
    Para = get_2_5Dpara(CData.srcloc, M2.b, M2.c, [], 4, CData.recloc, CData.srcnum);
else
    Para = [];
end
% size(dobs.MT.data)
% compute the current noise using the current sigma
[noise_current] = estimate_noise(CData, sigma_current);
data_current = Fwd_response(M1, M2, model_current, Para, CData);
        
% Compute likelihood and misfit
[like_current, nrms_current] = Residual(dobs, data_current, ...
    noise_current, static_current, CData);

static_proposed = static_current;
noise_proposed = noise_current;

samples.temperature = temperature;

% One row per ITERATION (CData.nsamples rows): row k is the state of the
% chain after iteration k, the new model if the proposal was accepted,
% otherwise the current model again. The rows are a plain MCMC chain, so
% burn-in, convergence checks and thinning work directly on the rows.
%   step     : move type proposed at the iteration (1 birth, 2 death,
%              3 move, 4 rho, 5 noise, 6 static)
%   accepted : 1 if the proposal was accepted (first or delayed stage)
%   delayed  : 1 if it was accepted at the delayed-rejection stage
samples.step = zeros(CData.nsamples,1);
samples.accepted = false(CData.nsamples,1);
samples.delayed = false(CData.nsamples,1);
samples.ncells = zeros(CData.nsamples,1);
samples.model = zeros(CData.nsamples,CData.maxnodes,3);
samples.like = zeros(CData.nsamples,1);
samples.misfit = zeros(CData.nsamples,1);
% samples.data = zeros(CData.nsamples, length(CData.MT.cord.y), 4, CData.MT.nfreq); % Add data
% initialise the sigma array only when the called for
if CData.hiercal_bayesian && strcmpi(CData.inversion_method,'MT') 
    samples.sigma = zeros(CData.nsamples,CData.MT_datasets);
else
    samples.sigma = [];
end
if CData.static_bayesian && strcmpi(CData.inversion_method,'MT') 
    samples.static = zeros(CData.nsamples, CData.MT.nobs,2);
else
    samples.static = [];
end

acceptance_count = zeros(2,6);  
acceptance_move_main = zeros(2,1);   acceptance_move_delayed = zeros(2,1);
acceptance_value_main = zeros(2,1);  acceptance_value_delayed = zeros(2,1);
acceptance_all = zeros(11,1);
nproposed = zeros(1,6);    % proposals per move type (sum = iterations)

for iteration = 1:CData.nsamples   % every iteration is stored

    accepted = false;
    delayed = false;
    accepted_main = false;
    accepted_delayed = false;
    skip = false;      % true if the likelihood could not be used

    lerr_delay = 0;   lerr = 0; prob = 0;
    ptype = proposeType(iteration, rand, CData);
    nproposed(ptype) = nproposed(ptype) + 1;
    if ptype == 1
        % cell birth will take place
%         fprintf('birth \n')
        [prob, lerr, model_proposed, CData] = cell_birth(model_current, CData);
%         fprintf('Birth: prob: %f, lerr: %f\n', prob, lerr);
    elseif ptype == 2
%         fprintf('death \n')
        % cell death will take place
        [prob, lerr, model_proposed, CData] = cell_death(model_current, CData);
%         fprintf('Death: prob: %f, lerr: %f\n', prob, lerr);
    elseif ptype == 3
%         fprintf('move \n')
        % cell location will move
        [lerr, model_proposed, CData, cell_indx] = cell_move(model_current, CData);
%         fprintf('Move: prob: %f, lerr: %f\n', lerr);
    elseif ptype == 4
%         fprintf('change \n')
        % cell in resistivity value of the node
        [lerr, model_proposed, CData, cell_indx] = change_rho(model_current, CData);
%         fprintf('Change: prob: %f, lerr: %f\n', lerr);
        % write_info(lerr, ptype);
    elseif ptype == 5
        % noise hyperparameter only; static shift unchanged
        [lerr, sigma_proposed] = change_noise(sigma_current, CData);
        static_proposed = static_current;
    elseif ptype == 6
        % static shift only; noise hyperparameter unchanged
        [lerr, static_proposed, CData] = change_distortion(static_current, CData);
        sigma_proposed = sigma_current;
    end

    if lerr == 1  % inside the prior
        if ptype <= 4
            % perform forward modelling 
            data_proposed = Fwd_response(M1, M2, model_proposed, Para, ...
                CData);
            noise_proposed = noise_current;
            static_proposed = static_current;
            % call for normalisation, but this will be zero for this case
            normalization = sum(log(noise_current./noise_proposed),'all');
            [like_proposed, nrms_proposed] = Residual(dobs, data_proposed,...
                noise_proposed, static_proposed, CData);

        elseif ptype >= 5
            % new noise will be estimated from the new sigma_proposed
            % call for computation of the uncertainities
            if ptype == 5
                [noise_proposed] = estimate_noise(CData, sigma_proposed);
                % call for normalisation, but this will NOT be zero
                if CData.MT.datatype_complex
                    normalization = 2*sum(log(noise_current./noise_proposed),'all');
                else
                    normalization = sum(log(noise_current./noise_proposed),'all');
                end
            else
                normalization = 0;
                noise_proposed = noise_current;
            end
            [like_proposed, nrms_proposed] = Residual(dobs, data_current,...
                noise_proposed, static_proposed, CData);
        end

        if abs(like_proposed) < CData.eps
            % the likelihood is not usable (failed forward calculation):
            % rejected, without a delayed-rejection stage. The iteration is
            % still stored (the current model is repeated).
            skip = true;
        end
    end

    if lerr == 1 && ~skip
        if ptype == 1
            if(CData.kernel==0)
                alpha = min([0,prob + (-like_proposed+like_current+normalization)/temperature]);
%                 fprintf('alpha: %f, prob: %f, like_proposed: %f, like_current:%f, normalizaiton: %f, lerr:%f\n', alpha, prob, like_proposed, like_current, normalization, lerr);
%                 fprintf('like_proposed: %f, like_current:%f\n', like_proposed, like_current);
            else
                alpha = min([0,(-like_proposed+like_current+normalization)/temperature]);
%                 fprintf('alpha: %f, like_proposed: %f, like_current:%f, normalizaiton: %f, lerr:%f\n', alpha, like_proposed, like_current, normalization, lerr);
%                   fprintf('like_proposed: %f, like_current:%f\n', like_proposed, like_current);
            end
        elseif ptype == 2
            if(CData.kernel==0)
                alpha = min([0,prob + (-like_proposed+like_current+normalization)/temperature]);
%                 fprintf('alpha: %f, prob: %f, like_proposed: %f, like_current:%f, normalization:%f, lerr:%f\n', alpha, prob, like_proposed, like_current, normalization, lerr);
%                   fprintf('like_proposed: %f, like_current:%f\n', like_proposed, like_current);
            else
                alpha = min([0,(-like_proposed+like_current+normalization)/temperature]);
%                 fprintf('alpha: %f, like_proposed: %f, like_current:%f, normalization:%f, lerr:%f\n', alpha, like_proposed, like_current, normalization, lerr);
%                   fprintf('like_proposed: %f, like_current:%f\n', like_proposed, like_current);
            end
        else
            % move, value change or noise
            alpha = min([0,(-like_proposed+like_current+normalization)/temperature]);
%             fprintf('alpha: %f, like_propose:%f, like_current: %f, normalization: %f, lerr:%f\n', alpha, like_proposed, like_current, normalization, lerr)
%               fprintf('like_proposed: %f, like_current:%f\n', like_proposed, like_current);
        end
        
        if alpha > log(rand)
            accepted = true;
            
            if (ptype == 3 || ptype == 4)
                % move and value change accepted in first attempt
                accepted_main = true;
            end
            acceptance_count(1,ptype) = acceptance_count(1,ptype) + 1;
            if ptype == 3
                acceptance_move_main(1) = acceptance_move_main(1) + 1;
            elseif ptype == 4
                acceptance_value_main(1) = acceptance_value_main(1) + 1;
            end
        else
            acceptance_count(2,ptype) = acceptance_count(2,ptype) + 1;
            if ptype == 3
                acceptance_move_main(2) = acceptance_move_main(2) + 1;
            elseif ptype == 4
                acceptance_value_main(2) = acceptance_value_main(2) + 1;
            end
        end
    end

    % if move and value change not accepted, try delayed rejection
    if (ptype == 3 || ptype == 4) && ~accepted && ~skip
        delayed = true;
        if ptype == 3
            [lerr_delay, model_delayed, CData] = cell_move_delayed(model_current, CData, cell_indx);
        elseif ptype == 4
            [lerr_delay, model_delayed, CData] = change_rho_delayed(model_current, CData, cell_indx);
        end
        % a delayed proposal outside the prior is a rejection
        if lerr_delay ~= 0
            % Call Forward responses for the desired case, MT/DC/Both
            data_delayed = Fwd_response(M1, M2, model_delayed, Para, CData);

            noise_delayed = noise_current;
            dist_delayed = static_current;
            % call for normalisation
            % normalization = sum(log(noise_current./noise_delayed),'all');
            normalization = 0;
            [like_delayed, nrms_delayed] = Residual(dobs, data_delayed, ...
                noise_delayed, dist_delayed, CData);

            % Let's compute the delayed alpha
            TT1 = (-like_delayed+like_current+normalization)/temperature;
            % log[q1(y2->y1)/q1(x->y1)], with the first-stage Gaussian
            % proposal and its actual standard deviation (see cell_move)
            if ptype == 3
                step_y = CData.sigma_loc_y * (CData.max_y-CData.min_y)/100;
                step_z = CData.sigma_loc_z * (CData.max_z-CData.min_z)/100;
                TT2y = ((model_proposed(cell_indx,1)-model_current(cell_indx,1))^2 - ...
                    (model_proposed(cell_indx,1)-model_delayed(cell_indx,1))^2)/(2*step_y^2);
                TT2z = ((model_proposed(cell_indx,2)-model_current(cell_indx,2))^2 - ...
                    (model_proposed(cell_indx,2)-model_delayed(cell_indx,2))^2)/(2*step_z^2);
                TT2 = TT2y + TT2z;
            elseif ptype == 4
                TT2 = ((model_proposed(cell_indx,3)-model_current(cell_indx,3))^2 - ...
                    (model_proposed(cell_indx,3)-model_delayed(cell_indx,3))^2)/(2*CData.sigma_rho^2);
            end

            if lerr == 0
                % the proposed model was out of bounds 
                alpha_delayed = min([0, TT1 + TT2]);
            else
                % the proposed model was not accepted
                TT3t = log(1-exp(min([0, (-like_proposed + like_delayed + normalization)/temperature])));
                TT3b = log(1-exp(alpha));
                TT3 = TT3t - TT3b;
                alpha_delayed = min([0, TT1 + TT2 + TT3]);
%                 disp(TT3)
            end
            % an unusable likelihood (failed forward calculation) is a rejection
            if abs(like_delayed) >= CData.eps && alpha_delayed > log(rand)
                accepted = true;
                accepted_delayed = true;
                acceptance_count(1,ptype) = acceptance_count(1,ptype) + 1;
                if ptype == 3
                    acceptance_move_delayed(1) = acceptance_move_delayed(1) + 1;
                elseif ptype == 4
                    acceptance_value_delayed(1) = acceptance_value_delayed(1) + 1;
                end
            else
                acceptance_count(2,ptype) = acceptance_count(2,ptype) + 1;
                if ptype == 3
                    acceptance_move_delayed(2) = acceptance_move_delayed(2) + 1;
                elseif ptype == 4
                    acceptance_value_delayed(2) = acceptance_value_delayed(2) + 1;
                end
            end
        end
    end

    % update the markov chain 
    if accepted
        if ~delayed
            % model was accepted in the first go
            like_current = like_proposed;
            nrms_current = nrms_proposed;
            noise_current = noise_proposed;
            if ptype <= 4   % vornoi model was changed
                model_current = model_proposed;
                data_current = data_proposed;
            elseif ptype == 5            % noise hyperparameter was updated
                sigma_current = sigma_proposed;
            elseif ptype == 6            % static shift was updated
                static_current = static_proposed;
            end
        elseif accepted && accepted_delayed
            % model was accepted at the first attempt
            like_current = like_delayed;
            nrms_current = nrms_delayed;
            noise_current = noise_delayed;
            model_current = model_delayed;
            data_current = data_delayed;
        end
%         fprintf('getting accepted\n')
    end
    
    % store the state of the chain at EVERY iteration: the new model if
    % accepted, otherwise the current model again
    samples = store_sample(samples, iteration, ptype, model_current, ...
        nrms_current, like_current, sigma_current, static_current, CData);
    samples.accepted(iteration) = accepted;
    samples.delayed(iteration) = accepted_delayed;
    
    if sum(acceptance_count(1:2,:), 'all') > 0
        acceptance_all(1) = 100*sum(acceptance_count(1,:))/sum(acceptance_count(1:2,:), 'all');
    end
    for iptype = 1:6
        if sum(acceptance_count(1:2,iptype)) > 0
            acceptance_all(iptype+1) = 100*acceptance_count(1,iptype)/sum(acceptance_count(1:2,iptype));
        end
    end
    if sum(acceptance_move_main(1:2)) > 0
        acceptance_all(8) = 100*acceptance_move_main(1)/sum(acceptance_move_main(1:2));
    end
    if sum(acceptance_move_delayed(1:2))> 0
        acceptance_all(9) = 100*acceptance_move_delayed(1)/sum(acceptance_move_delayed(1:2));
    end
    if sum(acceptance_value_main(1:2))> 0
        acceptance_all(10) = 100*acceptance_value_main(1)/sum(acceptance_value_main(1:2));
    end
    if sum(acceptance_value_delayed(1:2))> 0
        acceptance_all(11) = 100*acceptance_value_delayed(1)/sum(acceptance_value_delayed(1:2));
    end
    
    samples.acceptance_all = acceptance_all;
    samples.acceptance_count = acceptance_count;
    if ~exist('prob', 'var') || isempty(prob)
        prob = 0;
    end
end
% iterations in this call (= stored rows) and proposals per move type
samples.iterations = CData.nsamples;
samples.nproposed = nproposed;
% fixed (alphabetical) field order, so steps from different runs and older
% chain files can be stored in one struct array (see initialise_chain)
samples = orderfields(samples);

end

function samples = store_sample(samples, iselect, ptype, model, nrms, ...
    like, sigma, static, CData)
% Store the state of the Markov chain after iteration iselect.
nn = size(model, 1);
samples.ncells(iselect) = nn;
samples.step(iselect) = ptype;
samples.misfit(iselect) = nrms;
samples.model(iselect,1:nn,1:3) = model;
samples.like(iselect) = like;
if ~strcmpi(CData.inversion_method,'MT_DC')
    if CData.hiercal_bayesian
        samples.sigma(iselect,:) = sigma;
    end
    if CData.static_bayesian
        samples.static(iselect,:,:) = static;
    end
end
end















