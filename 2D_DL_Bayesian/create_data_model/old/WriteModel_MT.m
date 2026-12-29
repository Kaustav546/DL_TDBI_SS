function status = WriteModel_MT(fname, M1, type)
% write grid information and resistivity matrix in outfile for plotting
% latter, No air layers will be written. 8 layers are in the air
% allow for both true and inverted final model if any by setting model =
% 'TRUE MODEL' or 'INVERTED MODEL'
% allows for natural log resistivity by setting type = 'LOGE'
% perms : permission for file writting file. e.g. 'w', 'a'; default 'w' (new file)

if nargin < 3 || isempty(type)
    type = 'LINEAR';
end

% Convert values back to resistivities from the conductivities;
M1.reg = exp(M1.reg);        % Log to Linear conductivity scale
M1.reg = 1 ./ M1.reg;        % conductivity to resistivity conversion

if strcmp(type,'LOGE')
    M1.reg = log(M1.reg);         % Conversion to Log base e
elseif strcmp(type,'LOG10')
    M1.reg = log10(M1.reg);       % Conversion to Log base 10
end

fileID = fopen(fname,'w');
fprintf(fileID,'%s\n','MODEL' );       % True model

% These are total cells, while going in modelling find out number of grids
ny = length(M1.b);       nz = length(M1.c);
nz = nz-M1.nzAir;   

fprintf(fileID,'%d %d %s %s\r\n', ny, nz, 'TYPE   ', type);
for i = 1:ny
    fprintf(fileID,'%G ', M1.b(i));
end
fprintf(fileID, '\n');
for i = 1:nz
    fprintf(fileID,'%G ', M1.c(i+M1.nzAir));
end
fprintf(fileID, '\n');
for iz = 1:nz
    fprintf(fileID, '\n');
    for iy = 1:ny
        % disp([nz size(M1.reg) iy iz iz+M1.nzAir])
        fprintf(fileID,'%+13.5E', M1.reg(iy, iz+M1.nzAir));
    end
end
fprintf(fileID, '\n');
fprintf(fileID,'%10.2f %10.2f\n', M1.origin(1:2));     % Origin
try
    fprintf(fileID,'%4.2f \n', M1.rotdeg);
catch
    fprintf(fileID,'%4.2f \n', 0);
end
status = fclose(fileID);
end