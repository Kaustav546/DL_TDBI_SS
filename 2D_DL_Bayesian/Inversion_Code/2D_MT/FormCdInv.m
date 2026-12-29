function  CData = FormCdInv(dobs, CData, factor)
% Form data weights based on the errors. common to both MT and DC.
% Conversion from 3D to 2D array based on the number of components
% Data Covariance Matrix, inverse stored or convert the logical 0's and 1's
% to a 2D array for muting the data set due to missing components
% For complex data set, number of data points are double

if nargin == 2    factor = [];  end
fid = fopen(CData.LogFile,'a');

% Data weights for MT data
CData.MT.err = [];   CData.DC.err = [];
CData.MT.errindx = [];  CData.DC.errindx = [];
if strcmpi(CData.inversion_method,'mt') || strcmpi(CData.inversion_method,'mt_dc')
    i2 = 0;
    for i = 1:CData.MT.NoofDataTypes
        datatype = strtrim(char(CData.MT.datatype{i}));
        switch(datatype)
            case 'TE_Impedance'
                i1 = i2+1; i2 = i2 + CData.MT.nobs;
                CData.MT.err(i1:i2,:) = dobs.MT.err(:,1,:);
                CData.MT.errindx(i1:i2,:) = dobs.MT.errindx(:,1,:);
            case 'TM_Impedance'
                i1 = i2+1; i2 = i2 + CData.MT.nobs;
                CData.MT.err(i1:i2,:) = dobs.MT.err(:,2,:);
                CData.MT.errindx(i1:i2,:) = dobs.MT.errindx(:,2,:);
            case 'TE_Rho_Phase'
                i1 = i2+1; i2 = i2 + CData.MT.nobs;
                CData.MT.err(i1:i2,:) = dobs.MT.err(:,1,:);
                CData.MT.errindx(i1:i2,:) = dobs.MT.errindx(:,1,:);
                i1 = i2+1; i2 = i2 + CData.MT.nobs;
                CData.MT.err(i1:i2,:) = dobs.MT.err(:,2,:);
                CData.MT.errindx(i1:i2,:) = dobs.MT.errindx(:,2,:);
            case 'TM_Rho_Phase'
                i1 = i2+1; i2 = i2 + CData.MT.nobs;
                CData.MT.err(i1:i2,:) = dobs.MT.err(:,3,:);
                CData.MT.errindx(i1:i2,:) = dobs.MT.errindx(:,3,:);
                i1 = i2+1; i2 = i2 + CData.MT.nobs;
                CData.MT.err(i1:i2,:) = dobs.MT.err(:,4,:);
                CData.MT.errindx(i1:i2,:) = dobs.MT.errindx(:,4,:);
        end
    end

%     if strcmpi(CData.inversion_method,'mt_dc') && ~isempty(factor)
%         if CData.JTd_DC > CData.JTd_MT
%             Cd = factor * Cd;
%             fprintf('%s\n','  MT data weights are up-weighted');
%             fprintf(fid,'%s\n','  MT data weights are up-weighted');
%         end
%     end
end
% Data weights for DC data
if strcmpi(CData.inversion_method,'dc') || strcmpi(CData.inversion_method,'mt_dc')
    % compute total number of elements
    CData.DC.Ndata = sum(CData.DC.id(:));    
    CData.DC.err = dobs.DC.err;
    
%     if strcmpi(CData.inversion_method,'mt_dc') && ~isempty(factor)
%         if CData.JTd_MT > CData.JTd_DC
%             Cd = factor * Cd;
%             fprintf('%s\n','  DC data weights are up-weighted');
%             fprintf(fid,'%s\n','  DC data weights are up-weighted');
%         end
%     end
    % avoid division by zero in case of log(rho) as the error as assigned as 1
    % changes to zero hence Inf
    CData.DC.err(isinf(CData.DC.Cd)) = 1;
end
fclose(fid);
end