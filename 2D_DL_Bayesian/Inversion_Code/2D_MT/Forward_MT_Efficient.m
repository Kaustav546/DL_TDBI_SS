function dcomp = Forward_MT_Efficient(M1, CData)

% function for multi-frequency forward modelling in conscise form using
% parallel computing over frequency
for i = 1:CData.MT.NoofDataTypes
    datatype = strtrim(char(CData.MT.datatype{i}));
    if strcmpi(datatype,'TE_Impedance') || strcmpi(datatype,'TE_Rho_Phase')
        % Average conductivity/resistivity on the internal nodes.
        [M1, diag2DTE] = AverageSigma_MT (M1, 'TE');
        CData.M1DTE = matrix_1D(M1, 'TE');
        CData.M2DTE = matrix_2D(M1, 'TE');
        rhs1D = zeros(M1.nz+1,1);   rhs1D(1) = 1;
        diag1D = ones (M1.nz+1,1);
        dTE = zeros(CData.MT.nobs,CData.MT.nfreq);
        
        for ifreq = 1:CData.MT.nfreq
            % compute the 1D field 
            ii_omega_mu0 = CData.MT.ii*CData.mu0*CData.MT.omega(ifreq);
            % 1D field
            temp = ii_omega_mu0 * diag1D; temp1 = temp;     temp2 = temp;
            temp1(2:end-1) = temp(2:end-1) .* squeeze(M1.sx(1,2:end-1))';
            % rhs1D is not a complex variable
            EF1DL = (CData.M1DTE - spdiags(temp1, 0, M1.nz+1, M1.nz+1)) \ rhs1D; 
            temp2(2:end-1) = temp(2:end-1) .* squeeze(M1.sx(end,2:end-1))';
            EF1DR = (CData.M1DTE - spdiags(temp2, 0, M1.nz+1, M1.nz+1)) \ rhs1D;
            % rhs vector for the 2D field
            rhs2D = form_rhsvec(M1, EF1DL, EF1DR, 'TE');
            % 2D field solutions
            EF2D = (CData.M2DTE - spdiags(ii_omega_mu0*diag2DTE, 0, (M1.ny+1)*(M1.nz+1), (M1.ny+1)*(M1.nz+1))) \ rhs2D;

            % interpolation and the impedance
            dTE(:, ifreq) = OutputInterp(EF2D, CData, ifreq, 'TE');
        end
    elseif strcmpi(datatype,'TM_Impedance') || strcmpi(datatype,'TM_Rho_Phase')
        clear temp diag1D

        % call the constant parameters
        M1 = AverageSigma_MT (M1, 'TM');
        [~, M1DTML, M1DTMR] = matrix_1D(M1, 'TM');
        [~, ~, M2DTM, diag2DTM] = matrix_2D(M1, 'TM');
        rhs1D = zeros(M1.nzn+1,1);   rhs1D(1) = 1;
        diag1D = ones (M1.nzn+1,1);
        dTM = zeros(CData.MT.nobs,CData.MT.nfreq);
        for ik = 1:CData.MT.nobs
            CData.rhoTM(ik,1) = 10.^(-M1.regn(CData.irho(ik,1),CData.irho(ik,2)));
            % represents the linear resistivity
        end        
        
        for ifreq = 1:CData.MT.nfreq
            ii_omega_mu0 = CData.MT.ii*CData.mu0*CData.MT.omega(ifreq);
            temp = ii_omega_mu0 * diag1D; 
            HF1DL = (M1DTML + spdiags(temp, 0, M1.nzn+1, M1.nzn+1)) \ rhs1D; 
            HF1DR = (M1DTMR + spdiags(temp, 0, M1.nzn+1, M1.nzn+1)) \ rhs1D;  
            
            % rhs vector for the 2D field
            rhs2D = form_rhsvec(M1, HF1DL, HF1DR, 'TM');
%             disp('rhs2D')
%             fprintf('rhs2D %f \n', rhs2D)
            
            % 2D field solutions
            HF2D = (M2DTM - spdiags(ii_omega_mu0*diag2DTM, 0, (M1.ny+1)*(M1.nzn+1), (M1.ny+1)*(M1.nzn+1))) \ rhs2D;
 
            % interpolation and the impedance
            dTM(:, ifreq) = OutputInterp(HF2D, CData, ifreq, 'TM');
%             fprintf('shape of %f, %f and %f \n', size(HF2D),size(temp1), size(temp2))
        end
    end   
end

% assembe all the data togather as required
dcomp.data = zeros(CData.MT.nobs,4,CData.MT.nfreq);
for i = 1:CData.MT.NoofDataTypes
    datatype = strtrim(char(CData.MT.datatype{i}));
    switch(datatype)
        case 'TE_Impedance'
            dcomp.data(:,1,:) = dTE;
        case 'TM_Impedance'
            dcomp.data(:,2,:) = dTM;
        case 'TE_Rho_Phase'
            dcomp.data(:,1,:) = real(dTE);
            dcomp.data(:,2,:) = imag(dTE);
        case 'TM_Rho_Phase'
            dcomp.data(:,3,:) = real(dTM);
            dcomp.data(:,4,:) = imag(dTM);
    end
end
% dcomp.data = CData.MT.id(:,1:4,:) .* dcomp.data ;   % put zeros for missing components
dcomp.err = 1.0E+15*ones(size(dcomp.data));
dcomp.id = CData.MT.id;
end
%%

%% Form the constant coefficients matrices
function [M1DTE, M1DTML, M1DTMR] = matrix_1D(M1, imode)
M1DTE = []; M1DTML = []; M1DTMR = [];

if strcmp(imode,'TE')
    nz = M1.nz;   % total number of cells present in the model, nz+1 (number of grids)
    N = 3*(nz-1) + 2;
    p = zeros(N,1);  q = p;   r = p;  rhsvec = zeros(nz+1,1);
    
    s = 0;
    for iz = 1:nz+1
        if(iz == 1)              % Top surface, EF = 1.0;
            s = s+1;	p(s) = 1;	q(s) = 1;		r(s) = 1;
            rhsvec(iz) = 1.0;     % RHS, B.C.
        elseif(iz == nz+1)        % Bottom Boundary
            s = s+1;	p(s) = iz;	q(s) = iz;		r(s) = 1;
        else                     % All other nodes
            Tz(1) = 1.0/M1.c(iz-1)/M1.ch(iz);
            Tz(3) = 1.0/M1.c(iz)/M1.ch(iz);
            Tz(2) = -(Tz(1)+Tz(3));
            s = s+1;	p(s) = iz;	q(s) = iz-1;	r(s) = Tz(1);
            s = s+1;	p(s) = iz;	q(s) = iz;		r(s) = Tz(2);
            s = s+1;	p(s) = iz;	q(s) = iz+1;	r(s) = Tz(3);
        end
    end
    M1DTE = sparse(p(1:s), q(1:s), r(1:s), nz+1, nz+1);
else
    % begin computing everything from the surface z == 0;
    nz = M1.nzn;   % total number of cells present in the model, nz+1 (number of grids)
    N = 3*(nz-1) + 2;
    
    p = zeros(N,1);  q = p;   r = p;  s=0;
    temp = squeeze(10.^(-M1.regn(1,:)));        temp(end+1)=temp(end);
    for iz = 1:nz+1              
        if(iz == 1)              % Top surface, EF = 1.0;
            s = s+1;	p(s) = 1;	q(s) = 1;		r(s) = 1;
        elseif(iz == nz+1)        % Bottom Boundary
            s = s+1;	p(s) = iz;	q(s) = iz;		r(s) = 1;
        else                     % All other nodes
            RhoAvg = (M1.cn(iz+1)*temp(iz+1) + M1.cn(iz)*temp(iz))/(2.0*M1.chn(iz+1));
            RhoDerv = (temp(iz+1) - temp(iz))/M1.chn(iz+1);
%             disp((M1.cn(iz)*M1.cn(iz+1)))
            Tz = [(2.0*RhoAvg - M1.cn(iz+1)*RhoDerv)/(2.0*M1.cn(iz)*M1.chn(iz+1))
                 -(2.0*RhoAvg/(M1.cn(iz)*M1.cn(iz+1)))
                  (2.0*RhoAvg + M1.cn(iz)*RhoDerv)/(2.0*M1.cn(iz+1)*M1.chn(iz+1))];
            
            s = s+1;	p(s) = iz;	q(s) = iz-1;	r(s) = Tz(1);
            s = s+1;	p(s) = iz;	q(s) = iz;		r(s) = Tz(2);
            s = s+1;	p(s) = iz;	q(s) = iz+1;	r(s) = Tz(3);
        end
    end
    M1DTML = sparse(p(1:s), q(1:s), r(1:s), nz+1, nz+1);
    
    p = zeros(N,1);  q = p;   r = p;  s=0;
    temp = squeeze(10.^(-M1.regn(end,:)));      temp(end+1)=temp(end);
    for iz = 1:nz+1              
        if(iz == 1)              % Top surface, EF = 1.0;
            s = s+1;	p(s) = 1;	q(s) = 1;		r(s) = 1;
        elseif(iz == nz+1)        % Bottom Boundary
            s = s+1;	p(s) = iz;	q(s) = iz;		r(s) = 1;
        else                     % All other nodes
            RhoAvg = (M1.cn(iz+1)*temp(iz+1) + M1.cn(iz)*temp(iz))/(2.0*M1.chn(iz+1));
            RhoDerv = (temp(iz+1) - temp(iz))/M1.chn(iz+1);
            Tz = [(2.0*RhoAvg - M1.cn(iz+1)*RhoDerv)/(2.0*M1.cn(iz)*M1.chn(iz+1))
                 -(2.0*RhoAvg/(M1.cn(iz)*M1.cn(iz+1)))
                  (2.0*RhoAvg + M1.cn(iz)*RhoDerv)/(2.0*M1.cn(iz+1)*M1.chn(iz+1))];
            s = s+1;	p(s) = iz;	q(s) = iz-1;	r(s) = Tz(1);
            s = s+1;	p(s) = iz;	q(s) = iz;		r(s) = Tz(2);
            s = s+1;	p(s) = iz;	q(s) = iz+1;	r(s) = Tz(3);
        end
    end
    M1DTMR = sparse(p(1:s), q(1:s), r(1:s), nz+1, nz+1);
end
end

function [M2DTE, diag2DTE, M2DTM, diag2DTM] = matrix_2D(M1, imode)
% form the secondary field matrices
M2DTE = []; diag2DTE =[]; M2DTM = []; diag2DTM = [];

if strcmp(imode,'TE')
    Ny = M1.ny+1;     Nz = M1.nz+1;
    N = 5*(Ny-2)*(Nz-2) + 2*Ny + 2*Nz - 4;
    p = zeros(N, 1);  q = p;  r = p;
    diag2DTE = zeros(Ny*Nz, 1);
    m = 0; s = 0;
    for iz = 1:Nz
        for iy = 1:Ny
            m = m+1;
            
            if(iy > 1 && iy < Ny) && (iz > 1 && iz < Nz)
                % All the internal nodes
                Ty(1) = 1.0/(M1.ch(iz)*M1.c(iz-1));
                Ty(2) = 1.0/(M1.bh(iy)*M1.b(iy-1));
                Ty(4) = 1.0/(M1.bh(iy)*M1.b(iy));
                Ty(5) = 1.0/(M1.ch(iz)*M1.c(iz));
                Ty(3) = -(Ty(1)+Ty(2)+Ty(4)+Ty(5));
                diag2DTE(m, 1) = M1.sx(iy,iz);
                
                s = s+1;       p(s) = m;     q(s) = m-Ny;    r(s) = Ty(1);
                s = s+1;       p(s) = m;     q(s) = m-1;     r(s) = Ty(2);
                s = s+1;       p(s) = m;     q(s) = m;       r(s) = Ty(3);
                s = s+1;       p(s) = m;     q(s) = m+1;     r(s) = Ty(4);
                s = s+1;       p(s) = m;     q(s) = m+Ny;    r(s) = Ty(5);
            elseif(iz == 1 && iy > 1 && iy < Ny)
                % Top surface nodes, field is set as 1.0
                s = s+1;       p(s) = m;     q(s) = m;       r(s) = 1;
            else
                % Left and right and bottom boundary nodes
                s = s+1;       p(s) = m;     q(s) = m;       r(s) = 1;
            end
        end
    end
    M2DTE = sparse(p, q, r, Ny*Nz, Ny*Nz);
elseif strcmp(imode,'TM')
    temp = 10.^(-M1.regn);
    Ny = M1.ny+1;     Nz = M1.nzn+1;
    N = 5*(Ny-2)*(Nz-2) + 2*Ny + 2*Nz - 4;
    p = zeros(N, 1);  q = p;  r = q;
    diag2DTM = zeros(Ny*Nz, 1);
    m = 0; s=0;
    for iz = 1:Nz
        for iy = 1:Ny
            m = m+1;
            
            % M1.sx is the resistivities of the blocks
            if(iy > 1 && iy < Ny) && (iz > 1 && iz < Nz)
                derz1 = temp(iy-1,iz-1)*M1.b(iy-1)+ temp(iy,iz-1)*M1.b(iy);
                derz1 = derz1/(M1.b(iy) + M1.b(iy-1));  % average res at node (iy,iz-1/2)
                
                derz2 = temp(iy-1,iz)*M1.b(iy-1)+ temp(iy,iz)*M1.b(iy);
                derz2 = derz2/(M1.b(iy-1) + M1.b(iy));  % average res at node (iy,iz+1/2)
                
                dery1 = temp(iy-1,iz-1)*M1.cn(iz-1) + temp(iy-1,iz)*M1.cn(iz);
                dery1 = dery1/(M1.cn(iz-1) + M1.cn(iz));  % average res at node (iy-1/2,iz)
                
                dery2 = temp(iy,iz-1)*M1.cn(iz-1) + temp(iy,iz)*M1.cn(iz);
                dery2 = dery2/(M1.cn(iz-1) + M1.cn(iz));  % average res at node (iy+1/2,iz)
                
                % two point derivative formula
                derz = (derz2 - derz1)/M1.chn(iz);    % dres/dz = (res(iy,iz+1/2) - res(iy,iz-1/2))/ch(iz)
                dery = (dery2 - dery1)/M1.bh(iy);    % dres/dy
                
                % Three point derivative formula for H derivative
                c2 = M1.cn(iz-1)/(M1.cn(iz)*(M1.cn(iz)+M1.cn(iz-1)));
                c1 = (M1.cn(iz)-M1.cn(iz-1))/(M1.cn(iz)*M1.cn(iz-1));
                c0 = -M1.cn(iz)/(M1.cn(iz-1)*(M1.cn(iz)+M1.cn(iz-1)));
                
                b2 = M1.b(iy-1)/(M1.b(iy)*(M1.b(iy)+M1.b(iy-1)));
                b1 = (M1.b(iy)-M1.b(iy-1))/(M1.b(iy)*M1.b(iy-1));
                b0 = -M1.b(iy)/(M1.b(iy-1)*(M1.b(iy)+M1.b(iy-1)));
                
                % The derivative of H  w.r.t. to z and y are added to the off
                % diagonal elements of the coefficient Matrix and to the
                % diagonal elements also if grids are non-symmetric about
                % the interface
                
                Ty(1) = M1.sx(iy,iz)/(M1.chn(iz)*M1.cn(iz-1)) + derz*c0;
                Ty(2) = M1.sx(iy,iz)/(M1.bh(iy)*M1.b(iy-1)) + dery*b0;
                Ty(3) = M1.sx(iy,iz)*(-2/(M1.cn(iz-1)*M1.cn(iz)) - 2/(M1.b(iy-1)*M1.b(iy))) + derz*c1 + dery*b1;
                Ty(4) = M1.sx(iy,iz)/(M1.bh(iy)*M1.b(iy)) + dery*b2;
                Ty(5) = M1.sx(iy,iz)/(M1.chn(iz)*M1.cn(iz)) + derz*c2;
                diag2DTM(m,1) = 1;
                s = s+1;       p(s) = m;     q(s) = m-Ny;    r(s) = Ty(1);
                s = s+1;       p(s) = m;     q(s) = m-1;     r(s) = Ty(2);
                s = s+1;       p(s) = m;     q(s) = m;       r(s) = Ty(3);
                s = s+1;       p(s) = m;     q(s) = m+1;     r(s) = Ty(4);
                s = s+1;       p(s) = m;     q(s) = m+Ny;    r(s) = Ty(5);
            elseif(iz == 1 && iy > 1 && iy < Ny)
                % Top surface nodes, field is set as 1.0
                s = s+1;       p(s) = m;     q(s) = m;       r(s) = 1;
            else
                % Left and right and bottom boundary nodes
                s = s+1;       p(s) = m;     q(s) = m;       r(s) = 1;
            end
        end
    end
    M2DTM = sparse(p(1:s), q(1:s), r(1:s), Ny*Nz, Ny*Nz);
end
end

function rhsvec = form_rhsvec(M1, EF1DL, EF1DR, imode)
% compute the right hand side vector after computing field for both faces
m = 0;  
if strcmp(imode,'TE')
    rhsvec = zeros((M1.ny+1)*(M1.nz+1), 1);
    % Top layer BC set as 1.0
    rhsvec(1:M1.ny+1) = 1;
    % Left B.C.
    rhsvec(1:M1.ny+1:(M1.ny+1)*(M1.nz+1)) = EF1DL;
%     fprintf('EF1DL from rhsvec: \t%f \n', EF1DL)
    % Right B.C.
    rhsvec(M1.ny+1:M1.ny+1:(M1.ny+1)*(M1.nz+1)) = EF1DR;
%     fprintf('EF1DR %f \n', EF1DR)
elseif strcmp(imode,'TM')
    rhsvec = zeros((M1.ny+1)*(M1.nzn+1), 1);
    % Top layer BC set as 1.0
    rhsvec(1:M1.ny+1) = 1;
    % Left B.C.
    rhsvec(1:M1.ny+1:(M1.ny+1)*(M1.nzn+1)) = EF1DL;
    % Right B.C.
    rhsvec(M1.ny+1:M1.ny+1:(M1.ny+1)*(M1.nzn+1)) = EF1DR;
end
end

function dpred = OutputInterp(ehfield, CData, ifreq, imode)
% computed impedance, and other transfer functions
% field    : E field or H field depending on the mode
% DataFull : At all the nodes. Sequance [Impedane, App res and Phase]
% Data     : Interpolated at the surface

f1 = CData.MT.f1/(CData.MT.omega(ifreq)*CData.mu0);    % factor in E to H conversion

if strcmp(imode,'TE')
    % compute interpolation of e and h field at the desired MT sites;
    e = CData.MT.Te * ehfield;
    h = f1 *(CData.MT.Teh * ehfield);
    dpred = e./h;
    % include the case over here
    for id = 1:CData.MT.NoofDataTypes
        datatype = strtrim(char(CData.MT.datatype{id}));
        switch(datatype)
            case 'TE_Rho_Phase'
                temp1 = ((abs(dpred)).^2)/(CData.MT.omega(ifreq) * CData.mu0);
                if strcmpi(CData.rho,'log10')
                    temp1 = log10(temp1);
                end
                temp2 = atan2d(CData.MT.isign*imag(dpred), real(dpred));
                % storing rho phase as complex number for the sake of
                % convenience
                dpred = complex(temp1,temp2);
        end
    end
elseif strcmp(imode,'TM')
    % compute interpolation of e and h field at the desired MT sites;
    h = CData.MT.Th * ehfield;
    e = CData.rhoTM .* (CData.MT.The * ehfield);   % need to multipy with sx !!!!!!!!!!
    dpred = e./h;
%     fprintf('size of e: %f ', size(e))
    for id = 1:CData.MT.NoofDataTypes
        datatype = strtrim(char(CData.MT.datatype{id}));
        switch(datatype)
            case 'TM_Rho_Phase'
                temp1 = ((abs(dpred)).^2)/(CData.MT.omega(ifreq) * CData.mu0);
                if strcmpi(CData.rho,'log10')
                    temp1 = log10(temp1);
                end
                temp2 = atan2d(CData.MT.isign*imag(dpred), real(dpred)) + 180;
                % storing rho phase as complex number for the sake of
                % convenience
                dpred = complex(temp1,temp2);
                
        end
    end
end
end

function [M1, diag2DTE] = AverageSigma_MT(M1, strng)
% Compute average conductivity at nodes inside the whole of the domain. 

Mtemp=M1;
if strcmp(strng,'TE')
    ny1 = M1.ny+1;     nz1 = M1.nz+1;
    temp = 10.^(M1.reg);      % For TE working with conductivity, convert log to linear
elseif strcmp(strng,'TM')
    % replace all the existing values by removing the top nzAir-1 layers
    M1.c=M1.cn; M1.ch=M1.chn; M1.nz=M1.nzn; M1.reg=M1.regn;
    ny1 = M1.ny+1;     nz1 = M1.nz+1;
    temp = 10.^(-M1.reg);     % For TM convert log to linear resistivity
end
% M1.sx(1:ny1-1,1:nz1-1) = temp;
% iy= 2:ny1-1; iz = 2:nz1-1;
% 
% [Y, Z] = ndgrid(M1.b, M1.c);
% M1.cell_volume = Y .* Z; 
% 
% sigma = M1.cell_volume(iy-1,iz-1) .* temp(iy-1,iz-1) + ...
%         M1.cell_volume(iy,iz-1)   .* temp(iy,iz-1) + ...
%         M1.cell_volume(iy-1,iz)   .* temp(iy-1,iz) + ...
%         M1.cell_volume(iy,iz)     .* temp(iy,iz);
% dV = M1.cell_volume(iy-1,iz-1) + M1.cell_volume(iy,iz-1) + ...
%     M1.cell_volume(iy-1,iz) + M1.cell_volume(iy,iz);
% M1.sx(iy, iz) = sigma./dV;    
% temp=M1.sx;     M1=Mtemp;       M1.sx=temp;
% return

m = 0;  diag2DTE = zeros(ny1*nz1, 1);
for iz = 1:nz1
    iz1 = max(1,iz-1);
    iz2 = min(M1.nz,iz);
    wz1 = 0.0;
    if(iz > 1) wz1 = M1.c(iz-1)/2.0;           end
    wz2 = M1.c(M1.nz)/2.0;
    if (iz < nz1) wz2 = M1.c(iz)/2.0;          end
    
    for iy  =  1:ny1
        iy1 = max(1,iy-1);
        iy2 = min(M1.ny,iy);
        wy1 = M1.b(1)/2.0;
        if(iy > 1) wy1 = M1.b(iy-1)/2.0;            end
        wy2 = M1.b(M1.ny)/2.0;
        if(iy < ny1) wy2 = M1.b(iy)/2.0;            end
        
        % M1.sx
        s1 = temp(iy1,iz1);        s2 = temp(iy2,iz1);
        s3 = temp(iy1,iz2);        s4 = temp(iy2,iz2);
        
        M1.sx(iy,iz) = wy1*wz1*s1 + wy2*wz1*s2 + wy1*wz2*s3 + wy2*wz2*s4;
        M1.sx(iy,iz) = M1.sx(iy,iz)/(M1.bh(iy)*M1.ch(iz));
        
        m = m + 1;
        if(iy > 1 && iy < ny1) && (iz > 1 && iz < nz1)
            diag2DTE(m, 1) = M1.sx(iy,iz);
        end
    end
end
temp=M1.sx;     M1=Mtemp;       M1.sx=temp;
end
