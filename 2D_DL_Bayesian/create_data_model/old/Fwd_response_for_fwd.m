function dHat = Fwd_response_for_fwd(M1, M2, model, Para, CData)

model(:,1:2) = model(:,1:2) * CData.scale;

if CData.mappingtype == 1
    % F = scatteredInterpolant(model(:,1), model(:,2), model(:,3),'nearest');
    % rho = F(CData.Yq, CData.Zq);
    for k = 1:3
        rho(:,:,k) = griddata(model(:,1), model(:,2), model(:,2+k), CData.Yq, CData.Zq, 'nearest');
    end
elseif CData.mappingtype == 2
    rho = model(end,3)*ones(length(CData.yind), length(CData.zind));
    for j = 1:length(CData.zind)
        for i = 1:length(CData.yind)
            cell_indx = dsearchn([model(:,1) model(:,2)], [CData.yind(i), CData.zind(j)]);
            rho(i,j,1:3) = model(cell_indx,3:5);
        end
    end
end
% Fit back the resistivity matrix into the main model for computing FWD
% response; the rho is log(resistivity) hence passed as
% log(conductivity);
[M1, M2, CData] = FitBackReg(CData, M1, M2, -rho);

% Compute and store the FWD response
if strcmpi(CData.inversion_method,'mt') || strcmpi(CData.inversion_method,'mt_dc')
    dpred = Forward_MT_Efficient(M1, CData);
    dHat.MT.data = dpred.data;
end
if strcmpi(CData.inversion_method,'dc') || strcmpi(CData.inversion_method,'mt_dc')
    dpred = Forward_DC(M2, Para, CData);
    % dpred = DCR_fwd(M2, CData);
    dpred = real(log10(dpred));
    % In case we have a non-zeros imaginary component
    % dpred(imag(dpred)~=0) = real(dpred);
    dHat.DC.data = dpred;	
end
end


function dobs = Forward_DC(M2, Para, CData)
% Para = get_2_5Dpara(CData.srcloc, M1.b, M1.c, [], 4, CData.recloc, CData.srcnum);
% compute the necassary corrections as required
% b = calcRHS_2_5(M2.b, M2.c, CData.srcloc);
b = boundary_correction_2_5(M2.b, M2.c, M2.reg, CData.srcloc, Para.k, Para.g);
Para.b = b;

dobs = dcfw2_5D(M2.reg, Para);

dobs = dobs.* CData.geom_factor;

end

function [M1, M2, CData] = FitBackReg(CData, M1, M2, m)
if strcmpi(CData.inversion_method,'mt') || strcmpi(CData.inversion_method,'mt_dc')
    iy1 = CData.MTpar.ily;  iy2 = CData.MTpar.iry-1;
    iz1 = CData.MTpar.iuz;  iz2 = CData.MTpar.idz-1;
    % Fit the model back in the resistivity matrix. 
    % need to convert log10 to loge values before filling them inside the
    % log(conductivity matrix)
    for k = 1:3
        M1.reg(iy1:iy2,iz1:iz2,k) = m(:,:,k);
    end

    % M1.reg(iy1:iy2,iz1:iz2) = 2.302585092994046 * m;   
    % resistivity matrix extracted for the TM mode.
    M1.regn = M1.reg(:,CData.nzAir:end,2:3);
    M1.regn(:,1,:) = M1.regn(:,2,:);
end

if strcmpi(CData.inversion_method,'dc') || strcmpi(CData.inversion_method,'mt_dc')
    iy1 = CData.DCpar.ily;   iy2 = CData.DCpar.iry-1;
    iz1 = CData.DCpar.iuz;   iz2 = CData.DCpar.idz-1;
    % Fit the model back in the resistivity matrix. log10(conductivity) is
    % passed, hence converting to linear conductivity values for the DC FWD
    % problem
    M2.reg(iy1:iy2,iz1:iz2) = 10.^m;
end
end