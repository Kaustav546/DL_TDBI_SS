function CData = ParameterCell(M1, CData, strng)
% Decides the range of parameters in terms of node numbers and arrange them
% in an array(size equal to total number of cells counted as in loop). The
% number of parameters are decided on the basis of inversion domain as given
% in the input file. If any of the value lies outside the range then the
% first or the last grid will be picked. Hence full domain inversion can
% be performed by extending the domain outwards. All the Model Parameters
% are stored as field in the CData

% Just by-passing previous version, and rewriting the domain as
% xl xr yl yr zu zd as 2, end-1, 2, end-1, top, end-1 so that they are
% consistent with DC

if strcmpi(strng,'MT')
    Mpar.ily = 2;          Mpar.iry = M1.ny;
    Mpar.iuz = M1.nzAir+1; Mpar.idz = M1.nz;
    Mpar.MT.iuz = Mpar.iuz;
    Mpar.iuzTM = 2;        Mpar.idzTM = M1.nzn;
end
if strcmpi(strng,'DC')
    Mpar.ily = 2;         Mpar.iry = M1.ny;
    Mpar.iuz = 1;         Mpar.idz = M1.nz;
    Mpar.DC.iuz = 1;
end

Mpar.Ny = Mpar.iry - Mpar.ily;
Mpar.Nz = Mpar.idz - Mpar.iuz;
Mpar.Npar = Mpar.Ny * Mpar.Nz;

% compute the new domain based on the given information
% Mpar = compute_new_domain(M1, CData, Mpar, strng);

CData.zind = M1.z(Mpar.iuz:Mpar.idz-1) + 0.5*M1.c(Mpar.iuz:Mpar.idz-1);
CData.yind = M1.y(Mpar.ily:Mpar.iry-1) + 0.5*M1.b(Mpar.ily:Mpar.iry-1);

% number of cells in each direction and total number.
Mpar.CellInfo(2) = Mpar.Ny;
Mpar.CellInfo(3) = Mpar.Nz;
Mpar.CellInfo(4) = Mpar.Npar;

if strcmpi(strng,'MT')
    CData.MTpar = Mpar;
else
    CData.DCpar = Mpar;
end
end


function Mpar = compute_new_domain(M1, CData, Mpar, strng)
% this computes new inversion domain on the basis of given domain limits in mts
M1.y = M1.y/CData.scale;

% compute for the left y- domain
ind = find(M1.y <= CData.min_y);
if ~isempty(ind)
    Mpar.ily = ind(end);
end

% compute for the right y- domain
ind = find(M1.y >= CData.max_y);
if ~isempty(ind)
    Mpar.iry = ind(1);
end

% compute for the right y- domain
if CData.logdomain == true
    ind = find(M1.z >= 10^CData.max_z);
else
    ind = find(M1.z >= CData.max_z);
end
if ~isempty(ind)
    Mpar.idz = ind(1);
end

% Resetting the values in case we have DC and by mistake full domain
% resetting for the joint inversion case
if strcmpi(CData.inversion_method,'MT_DC') || strcmpi(strng,'DC')
    if Mpar.ily == 1;         Mpar.ily = 2;     end
    if Mpar.iry == M1.ny+1;   Mpar.iry = M1.ny; end
    if Mpar.idz == M1.nz+1;   Mpar.idz = M1.nz; end
end

Mpar.Ny = Mpar.iry - Mpar.ily;
Mpar.Nz = Mpar.idz - Mpar.iuz;

Mpar.Npar = Mpar.Ny * Mpar.Nz;

end