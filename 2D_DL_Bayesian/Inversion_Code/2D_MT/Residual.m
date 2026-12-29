function [LF, nrms] = Residual(dobs, dHat, uncertainity, static, CData)
% Computes residual and arrange 2D/3D deltaR matrix to 1D/2D array
% Data misfit, These delta_R are the in the form of 2D/3D matrix. Also
% compute sum of squares (part of penality function)

np_MT=0; np_DC=0; LF_MT=0; LF_DC=0;

if strcmpi(CData.inversion_method,'MT') || strcmpi(CData.inversion_method,'MT_DC')
    if CData.static_bayesian
        % add static shift to the data
        if CData.MT.datatype_complex
            static = 10.^static;
            for j = 1:CData.MT.nfreq
                dHat.MT.data(:,1,j) = dHat.MT.data(:,1,j) .* static(:,1);
                dHat.MT.data(:,2,j) = dHat.MT.data(:,2,j) .* static(:,2);
            end
        else
            % the data is log10 rho, hence the addition
            for j = 1:CData.MT.nfreq
                dHat.MT.data(:,1,j) = dHat.MT.data(:,1,j) + static(:,1);
                dHat.MT.data(:,3,j) = dHat.MT.data(:,3,j) + static(:,2);
            end
        end
    end
    residual = []; 
    for i = 1:CData.MT.NoofDataTypes
        datatype = strtrim(char(CData.MT.datatype{i}));
        switch(datatype)
            case 'Off_Diagonal_Impedance'
                residual = [residual; squeeze(dobs.MT.data(:,2,:) - dHat.MT.data(:,2,:));
                                      squeeze(dobs.MT.data(:,3,:) - dHat.MT.data(:,3,:))];
            case {'Full_Impedance','Off_Diagonal_Rho_Phase','Phase_Tensor'}
                residual = [residual; squeeze(dobs.MT.data(:,1,:) - dHat.MT.data(:,1,:));
                                      squeeze(dobs.MT.data(:,2,:) - dHat.MT.data(:,2,:));
                                      squeeze(dobs.MT.data(:,3,:) - dHat.MT.data(:,3,:));
                                      squeeze(dobs.MT.data(:,4,:) - dHat.MT.data(:,4,:))];
            case 'Full_Vertical_Components'
                residual = [residual; squeeze(dobs.MT.data(:,5,:) - dHat.MT.data(:,5,:));
                                      squeeze(dobs.MT.data(:,6,:) - dHat.MT.data(:,6,:))];
            case 'TE_Impedance'
                residual = [residual; squeeze(dobs.MT.data(:,1,:) - dHat.MT.data(:,1,:))];
            case 'TM_Impedance'
                residual = [residual; squeeze(dobs.MT.data(:,2,:) - dHat.MT.data(:,2,:))];
            case 'TE_Rho_Phase'
                residual = [residual; squeeze(dobs.MT.data(:,1,:) - dHat.MT.data(:,1,:));
                                      squeeze(dobs.MT.data(:,2,:) - dHat.MT.data(:,2,:))];
            case 'TM_Rho_Phase'
                residual = [residual; squeeze(dobs.MT.data(:,3,:) - dHat.MT.data(:,3,:));
                                      squeeze(dobs.MT.data(:,4,:) - dHat.MT.data(:,4,:))];
        end
    end
    % Compute rms error
    err = residual ./ uncertainity;
    err = conj(err) .* err;
    LF_MT = sum(err(:));    np_MT = CData.MT.Ndata;
end

if strcmpi(CData.inversion_method,'dc') || strcmpi(CData.inversion_method,'mt_dc')
    residual = dobs.DC.data-dHat.DC.data;
    % Compute rms error
    err = residual ./ CData.DC.err_proposed;
    err = err .* err;
    LF_DC = sum(err(:));   np_DC = CData.DC.Ndata;    
end

% combined likelihood for both MT and the DC part
if CData.MT.datatype_complex 
    LF = 0.5 * LF_DC + LF_MT;
else
    LF = 0.5 * LF_DC + 0.5 * LF_MT;
end
if strcmpi(CData.inversion_method,'mt_dc')   
    % save all the three nRMS values
    nrms = [sqrt((LF_MT+LF_DC)/(np_MT+np_DC)) sqrt(LF_MT/np_MT)  sqrt(LF_DC/np_DC)];
else
    nrms = sqrt((LF_MT+LF_DC)/(np_MT+np_DC));
end
% fprintf('%s %f\n', 'nRMS', nrms);
% pause
end