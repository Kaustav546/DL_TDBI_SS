function [likelihood, model, sigma, static, dHat, swapCount] = ...
    swap_temperatures(likelihood, model, sigma, static, dHat, CData)

% fid = fopen(data.temperature_swap_file,'a');
if CData.jumptype == 0
    % randomly choose a temperature
    % select two chains, one cold and another warm
    indx_1 = randsample(find(CData.temperature==1),CData.nchain_for_PT);
    indx_2 = randsample(find(CData.temperature~=1),CData.nchain_for_PT);
    if isempty(indx_2)
        fprintf('%s\n','There are no warm chains');
        return
    end
    
    for i = 1:CData.nchain_for_PT
        like_1 = likelihood{indx_1(i)};          like_2 = likelihood{indx_2(i)};
        T_1 = CData.temperature(indx_1(i));      T_2 = CData.temperature(indx_2(i));

        if CData.hiercal_bayesian
            % compute the normalisation in case of hierircal 
            [MT_noise_1, DC_noise_1] = estimate_noise(CData, sigma{indx_1(i)});
            [MT_noise_2, DC_noise_2] = estimate_noise(CData, sigma{indx_2(i)});
            MT_normalization = 0;    DC_normalization = 0;
            if strcmpi(CData.inversion_method, 'MT') || strcmpi(CData.inversion_method, 'MT_DC')
                if CData.MT.datatype_complex
                    MT_normalization = 2*sum(log(MT_noise_1./MT_noise_2),'all');
                else
                    MT_normalization = sum(log(MT_noise_1./MT_noise_2),'all');
                end
            end
            if strcmpi(CData.inversion_method, 'DC') || strcmpi(CData.inversion_method, 'MT_DC')
                DC_normalization = sum(log(DC_noise_1./DC_noise_2),'all');
            end
            normalization = MT_normalization + DC_normalization;
            alpha_swap = min([0, -like_1/T_2 + like_2/T_2 - like_2/T_1 + like_1/T_1 + ...
                (1/T_1 - 1/T_2)*normalization]);
        else
            alpha_swap = min([0, -like_1/T_2 + like_2/T_2 - like_2/T_1 + like_1/T_1]);
        end
        % Now see if we want to swap
        if alpha_swap > log(rand)
            % let's swap the model and the likelihood
            temp = likelihood{indx_1(i)};  
            likelihood{indx_1(i)} = likelihood{indx_2(i)};
            likelihood{indx_2(i)} = temp;
            
            temp = model{indx_1(i)};  
            model{indx_1(i)} = model{indx_2(i)};
            model{indx_2(i)} = temp;
            
            temp = sigma{indx_1(i)};  
            sigma{indx_1(i)} = sigma{indx_2(i)};
            sigma{indx_2(i)} = temp;

            temp = dHat{indx_1(i)};  
            dHat{indx_1(i)} = dHat{indx_2(i)};
            dHat{indx_2(i)} = temp;
            
            temp = static{indx_1(i)};  
            static{indx_1(i)} = static{indx_2(i)};
            static{indx_2(i)} = temp;

            % fprintf('%s %2d %2d %s %4.2f %4.2f %s %2d\n','PT b/w',[indx_1(i) indx_2(i)],...
            %    ' and T ',[data.temperature(indx_1(i)) data.temperature(indx_2(i))],' step ', istep);
            % fprintf(fid, '%5d %5d %5d \n',[indx_1(i) indx_2(i) istep]);
            % swapCount{indx_1(i)}(istep) = 1;
            % swapCount{indx_2(i)}(istep) = 1;
            swapCount(i,1:2) = [indx_1(i) indx_2(i)];
            fprintf('%s \n','swapped ');
        else
            swapCount(i,1:2) = [0 0];
            fprintf('%s \n','NOT swapped ');
        end
    end
elseif CData.jumptype == 1
    % massive parallel jumps between various chains
    [indx_1, indx_2] = determinPerm(length(CData.temperature));
    
    for i = 1:length(indx_1)
        %twoInts = randperm(nChains,2);        
        like_1 =  likelihood{indx_1(i)};          like_2 = likelihood{indx_2(i)};
        T_1 = CData.temperature(indx_1(i));    T_2 = CData.temperature(indx_2(i));
        
        if CData.hiercal_bayesian
            % compute the normalisation in case of hierircal 
            [MT_noise_1, DC_noise_1] = estimate_noise(CData, sigma{indx_1(i)});
            [MT_noise_2, DC_noise_2] = estimate_noise(CData, sigma{indx_2(i)});
            MT_normalization = 0;    DC_normalization = 0;
            if strcmpi(CData.inversion_method, 'MT') || strcmpi(CData.inversion_method, 'MT_DC')
                if CData.MT.datatype_complex
                    MT_normalization = 2*sum(log(MT_noise_1./MT_noise_2),'all');
                else
                    MT_normalization = sum(log(MT_noise_1./MT_noise_2),'all');
                end
            end
            if strcmpi(CData.inversion_method, 'DC') || strcmpi(CData.inversion_method, 'MT_DC')
                DC_normalization = sum(log(DC_noise_1./DC_noise_2),'all');
            end
            normalization = MT_normalization + DC_normalization;
            alpha_swap = min([0, -like_1/T_2 + like_2/T_2 - like_2/T_1 + like_1/T_1 + ...
                (1/T_1 - 1/T_2)*normalization]);
        else
            alpha_swap = min([0, -like_1/T_2 + like_2/T_2 - like_2/T_1 + like_1/T_1]);
        end
        
        % Now see if we want to swap
        if log(rand) < alpha_swap
            % let's swap the model and the likelihood
            temp = likelihood{indx_1(i)};  
            likelihood{indx_1(i)} = likelihood{indx_2(i)};
            likelihood{indx_2(i)} = temp;
            
            temp = model{indx_1(i)};  
            model{indx_1(i)} = model{indx_2(i)};
            model{indx_2(i)} = temp;
            
            temp = sigma{indx_1(i)};  
            sigma{indx_1(i)} = sigma{indx_2(i)};
            sigma{indx_2(i)} = temp;
            
            temp = dHat{indx_1(i)};  
            dHat{indx_1(i)} = dHat{indx_2(i)};
            dHat{indx_2(i)} = temp;

            temp = static{indx_1(i)};  
            static{indx_1(i)} = static{indx_2(i)};
            static{indx_2(i)} = temp;
            
            % fprintf('%s %2d %2d %s %4.2f %4.2f %s %2d\n','PT b/w',[indx_1(i) indx_2(i)],...
            %    ' and T ',[data.temperature(indx_1(i)) data.temperature(indx_2(i))],' step ', istep);
            % fprintf(fid, '%5d %5d %5d \n',[indx_1(i) indx_2(i) istep]);
            
            %swapCount{indx_1(i)}(i) = 1;
            %swapCount{indx_2(i)}(i) = 1;
            swapCount(i,1:2) = [indx_1(i) indx_2(i)];
        else
            swapCount(i,1:2) = [0 0];
        end
    end
              
elseif CData.jumptype == 2
    % choose the nearest temperature

end
% fclose(fid);
end

function [p,q] = determinPerm(n)
%returns index pairs p,q form strictly upper triangular matrix
    k = randperm(n/2*(n-1));
    q = floor(sqrt(8*(k-1) + 1)/2 + 3/2);
    p = k - (q-1).*(q-2)/2;
end

function [noise_MT, noise_DC] = estimate_noise(CData, sigma)
% The variable sigma may contain both MT and DC in sequence
noise_MT = [];   noise_DC = [];
if strcmpi(CData.inversion_method, 'MT') || strcmpi(CData.inversion_method, 'MT_DC')
    sigma_MT = sigma(1:CData.MT_datasets);
    noise_MT = CData.MT.err;
    for idataset = 1:length(sigma_MT)
        indx = find(CData.MT.errindx == idataset);
        % update the value of uncertainity proposed
        noise_MT(indx) = sigma_MT(idataset) * CData.MT.err(indx);
    end
end
if strcmpi(CData.inversion_method, 'DC') || strcmpi(CData.inversion_method, 'MT_DC')
    % DC hyperparameters follow the MT ones
    sigma_DC = sigma(CData.MT_datasets+1:CData.number_of_datasets);
    noise_DC = CData.DC.err;
    for idataset = 1:length(sigma_DC)
        indx = find(CData.DC.errindx == idataset);
        % update the value of uncertainity proposed
        noise_DC(indx) = sigma_DC(idataset) * CData.DC.err(indx);
    end
end
% initialise the array
end