function [M1, CData] = ReadModel_MT(file, CData)
% Read True Model and store data in the structure form, M1.reg contains the
% conductivity values and not the resistivities and that in the LOG scale.
% Also if there is topograpgy/bathymetry then keep in mind z is +ve
% downward and -ve upwards. Following this convenction always.

M1.nzAir = CData.nzAir;      % nzAir cells in the air

if exist(file)
    fid = fopen(file,'r');  % read file
else
    fprintf('%s %s \n','No file exist by the name : ', file);
    error('Stop');
end

Line = fgets(fid);   % comment  Line for model
Line = fgets(fid);   Line = strtrim(Line);
[T] = sscanf(Line, '%d',[2 1]);
if findstr(Line,'LOGE')
    M1.type = 'LOGE';
elseif findstr(Line,'LOG10')
    M1.type = 'LOG10';
else
    M1.type = 'LINEAR';
end

M1.ny = T(1); M1.nz = T(2);                 % Total number of cells in each direction
M1.b = fscanf(fid,'%f',M1.ny);           % cell size in Y direction
M1.c = fscanf(fid,'%f',M1.nz);           % cell size in Z direction
      
% check whether grids are monotonically increasing or not
[ ~ ] = CheckGrids(M1);

M1.reg = zeros(M1.ny,M1.nz);
for iz = 1:M1.nz
    for iy = 1:M1.ny
        M1.reg(iy,iz+M1.nzAir) = fscanf(fid,'%f',1);
    end
end
CData.origin = fscanf(fid,'%f',2);    % Origin read from the file
M1.origin = CData.origin;    
CData.rotdeg = fscanf(fid,'%f',1);    % Rotation read from the file
if isempty(CData.rotdeg)
    CData.rotdeg = 0;
end
M1.rotdeg = CData.rotdeg;

% Will always working in the log, first convert to resistivity on linear
% scale
if strcmp(M1.type,'LOGE')
    M1.reg = exp(M1.reg);
end
% Reading Ends here

% Compute exact grids and half spacing;
M1 = GridSpacing( M1 );
M1.reg(:,1:M1.nzAir) = CData.AirReg;
% Add nzAir nodes in the Air. All the grids are stored in coloumn form
M1.nz = M1.nz+M1.nzAir;
alpha = 3;      i = 1;      j = 0;
for iz = M1.nzAir:-1:1
    j = j + 1;
    airthk(iz,1) = ((alpha)^(j-1))*M1.c(i);
    i = i+1;
end
% the topmost air layer has to be atleast 30 km
if (airthk(1) < 30000);    airthk(1) = 30000; end
Airgrids(M1.nzAir) = airthk(M1.nzAir);
for iz = M1.nzAir-1:-1:1
    Airgrids(iz) = Airgrids(iz+1) + airthk(iz);
end
Airgrids = -Airgrids';
M1.z = [Airgrids;      M1.z];

% Recomputing and storing them again    
for i = 1:M1.nz
    M1.c(i) = abs(M1.z(i+1)-M1.z(i));
end
for i = 1:M1.nz+1
    % centre points in each Z direction
    if(i > 1 && i <= M1.nz)
        M1.ch(i)=(M1.c(i-1)+M1.c(i))/2;
    else
        M1.ch(1)=M1.c(1);
        M1.ch(M1.nz+1)=M1.c(M1.nz);
        % M1.c(M1.nz+1)=M1.c(M1.nz);
    end
end

% Convert the resistivity values to the log conductivities;
M1.reg = 1 ./ M1.reg;       % conductivity values
M1.reg = log10(M1.reg);     % Log conductivity values, useful for inversion

% copy of model including a layer in the air which will be identical to the
% layer below the surface so as we can assume te first layer is doubly
% thick and the station lies at their mid-point. just a convenience to
% avoid making cganges to the interpolation matrix. 
% !!!!!! will not create much difference !!!!!!
M1.regn = M1.reg(:,CData.nzAir:end);
M1.nzn = M1.nz-(CData.nzAir-1);
M1.chn = M1.ch(CData.nzAir:end);
M1.cn = M1.c(CData.nzAir:end);  M1.cn(end+1) = M1.cn(end);
M1.zn = M1.z(CData.nzAir:end);  M1.chn(end+1) = M1.chn(end);
M1.regn(:,1)=M1.regn(:,2);    % replication layer below earth as above.
% Compute number of internal nodes for forming coefficient equation.
M1.nin = (M1.ny-1)*(M1.nz-1);
CData.nin = M1.nin;

fprintf('%s \n','======== MT Model Information ========');
fprintf('%s %d\n','  Total number of unknown E fields : ', M1.nin); 
if CData.itotal == 1
    fprintf('%s \n','  Computing for Total E fields');
else
    fprintf('%s \n','  Computing for Secondary E fields');
end
if CData.rotdeg < 0
    fprintf('%s %4.1f %s\n','  Rotation angle is N',abs(CData.rotdeg),'W');
elseif CData.rotdeg > 0
    fprintf('%s %4.1f %s\n','  Rotation angle is N',CData.rotdeg,'E');
else
    fprintf('%s \n','  No Rotation in model');
end    
fclose(fid);
end

function M1 = GridSpacing( M1 )
% Compute Grid and half spacing
    
M1.y = zeros(M1.ny+1,1);      M1.bh = zeros(M1.ny+1,1);
M1.z = zeros(M1.nz+1,1);      M1.ch = zeros(M1.nz+1,1);

% replaced with the origin consideration, for the modelling we have to
% consider this
if M1.origin(1) == 0
    M1.y(1) = -sum(M1.b)/2;    % First Grid
else
    M1.y(1) = M1.origin(1);
end
M1.z(1) = 0; % Always has to be zero, This will be the top of the model

for i = 1:M1.ny
    M1.y(i+1) = M1.y(i)+M1.b(i);
end
for i = 1:M1.nz
    M1.z(i+1) = M1.z(i)+M1.c(i);
end

for i=1:M1.ny+1
    % centre points in each Y direction 
    if(i > 1 && i<= M1.ny)
        M1.bh(i)=(M1.b(i-1)+M1.b(i))/2;
    else
        M1.bh(1)=M1.b(1);
        M1.bh(M1.ny+1)=M1.b(M1.ny);
    end
end
end

function[ status ] = CheckGrids(M1)
% check whether grids are monotonically increasing or not
for i = 1:M1.ny
    if(M1.b(i) <= 0)
        fprintf('%s \n','Grids are NOT monotonically increasing in Y-Direction');
        fprintf('%s \n',' ** ERROR IN GRIDS **');
        pause
    end
end
for i = 1:M1.nz
    if(M1.c(i) <= 0)
        fprintf('%s \n','Grids are NOT monotonically increasing in Z-Direction');
        fprintf('%s \n',' ** ERROR IN GRIDS **');
        pause
    end
end
status = 'ok';
end
