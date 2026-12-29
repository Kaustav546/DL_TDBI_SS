function[Hinv, dpred, ehfield] = OutputInterp(ehfield, CData, ifreq, imode)
% computed impedance, and other transfer functions
% field    : E field or H field depending on the mode
% DataFull : At all the nodes. Sequance [Impedane, App res and Phase]
% Data     : Interpolated at the surface

f1 = CData.MT.f1/(CData.MT.omega(ifreq)*CData.mu0);    % factor in E to H conversion

if strcmp(imode,'TE')
    % compute interpolation of e and h field at the desired MT sites;
    e = CData.MT.Te * ehfield;
    h = f1 *(CData.MT.Teh * ehfield);
    dtemp = e./h;
    Hinv = 1./h;   % Inverse of H used for inversion
elseif strcmp(imode,'TM')
    % compute interpolation of e and h field at the desired MT sites;
    h = CData.MT.Th * ehfield;
    e = CData.rhoTM .* (CData.MT.The * ehfield);   % need to multipy with sx !!!!!!!!!!
    dtemp = e./h;
    Hinv = 1./h;   % Inverse of H used for inversion
end

for id = 1:CData.MT.NoofDataTypes
    datatype = strtrim(char(CData.MT.datatype{id}));
    switch(datatype)
        case {'TE_Impedance','TM_Impedance'}
            dpred = dtemp;
        case 'TE_Rho_Phase'
            temp1 = ((abs(dtemp)).^2)/(CData.MT.omega(ifreq) * CData.mu0);
            temp2 = atan2d(CData.MT.isign*imag(dtemp), real(dtemp));
            % storing rho phase as complex number for the sake of
            % convenience
            dpred = complex(temp1,temp2);
        case 'TM_Rho_Phase'
            temp1 = ((abs(dtemp)).^2)/(CData.MT.omega(ifreq) * CData.mu0);
            temp2 = atan2d(CData.MT.isign*imag(dtemp), real(dtemp)) + 180;
            % storing rho phase as complex number for the sake of
            % convenience
            dpred = complex(temp1,temp2);  
    end
end