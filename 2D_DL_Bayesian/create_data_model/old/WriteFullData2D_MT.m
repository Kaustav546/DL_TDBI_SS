%%
function[status] = WriteFullData2D_MT(fname, AllData, T, cord, Stat, header, units, datatype_strng)
% Write full Data (Impedance and Tipper to the Output file fname
fileID = fopen(fname,'w');

if ~isfield(cord,'type')
    cord.type = '  Mesh';
end
if ~isfield(cord,'y')
    disp('Empty Field for station coordinates')
    disp('Provide at least x and y coordinates on the stations')
    pause
end

nfreq = length(T);      nobs = length(cord.y);        % [x, y, z] coordinates;

if ~isfield(cord,'z')
    cord.z(1:nobs,1) = 0;     % No topography
end

if nargin <= 4 || isempty(Stat)         % Station ID are not provides
    for i = 1:nobs
        Stat.code(i,:) = sprintf('%03d',i);
    end 
    Stat.lat(1:nobs) = 0;
    Stat.lon(1:nobs) = 0;
end
    
if nargin <= 5 || isempty(header)
    header = 'Synthetic 3D MT data written in Matlab';
end
if nargin <= 6 || isempty(units)
    units = '[V/m]/[A/m]';
end

if ~isfield(AllData,'err')         % No error is provided here
    AllData.err(nobs,6,nfreq) = 1.0;
end
    
% writting starts
for i = 1:length(datatype_strng)
    comp = ['TE';'TM'];
    datatype = datatype_strng{i};
    if strcmp(datatype,'TE_Impedance')
        fprintf(fileID,'%s %s\n','# ',header);                           % header
        comment = 'Period(s) Station Code Stat_Lat Stat_Lon Y(m) Z(m) Component Real Imag Error';
        fprintf(fileID,'%s %s\n','# ',comment);                          % another header
        comment = 'TE_Impedance';
        fprintf(fileID,'%s %s\n','> ',comment);                  % component
        fprintf(fileID,'%s %s\n','> ',AllData.signstr);                  % Sign string
        fprintf(fileID,'%s %s\n','> ',units);                    % Units
        fprintf(fileID,'%s %6.3f\n','> ',cord.orientation);      % Orientation
        fprintf(fileID,'%s %5.2f %5.2f\n','> ',cord.origin(1:2));% Origin
        fprintf(fileID,'%s %d %d\n','> ',nfreq,nobs);            % Freq and observation points
        
        % Full Impedance
        for k = 1:nobs
            for j = 1:nfreq
                fprintf(fileID,'%12.6E ',T(j)); % Period
                fprintf(fileID,'%s %8.3f %8.3f ',Stat.code(k,:),Stat.lat(k),Stat.lon(k)); % receiver
                fprintf(fileID,'%12.3f %12.3f %12.3f ',cord.x(k),cord.y(k),cord.z(k)); % receiver x,y,z
                fprintf(fileID,'%s %15.6E %15.6E %15.6E\n',comp(i,:),real(AllData.data(k,1,j)),imag(AllData.data(k,1,j)),AllData.err(k,1,j)); % data
            end
        end
    end
    comp = ['TE';'TM'];
    if strcmp(datatype,'TM_Impedance')
        fprintf(fileID,'%s %s\n','# ',header);                           % header
        comment = 'Period(s) Station Code Stat_Lat Stat_Lon X(m) Y(m) Z(m) Component Real Imag Error';
        fprintf(fileID,'%s %s\n','# ',comment);                          % another header
        comment = 'TM_Impedance';
        fprintf(fileID,'%s %s\n','> ',comment);                  % component
        fprintf(fileID,'%s %s\n','> ',AllData.signstr);                  % Sign string
        fprintf(fileID,'%s %s\n','> ',units);                    % Units
        fprintf(fileID,'%s %6.3f\n','> ',cord.orientation);      % Orientation
        fprintf(fileID,'%s %5.2f %5.2f\n','> ',cord.origin(1:2));% Origin
        fprintf(fileID,'%s %d %d\n','> ',nfreq,nobs);            % Freq and observation points
        
        % Full Impedance
        for k = 1:nobs
            for j = 1:nfreq
                fprintf(fileID,'%12.6E ',T(j)); % Period
                fprintf(fileID,'%s %8.3f %8.3f ',Stat.code(k,:),Stat.lat(k),Stat.lon(k)); % receiver
                fprintf(fileID,'%12.3f %12.3f %12.3f ',cord.x(k),cord.y(k),cord.z(k)); % receiver x,y,z
                fprintf(fileID,'%s %15.6E %15.6E %15.6E\n',comp(i,:),real(AllData.data(k,2,j)),imag(AllData.data(k,2,j)),AllData.err(k,2,j)); % data
            end
        end
    end
    comp = ['RHOXY';'PHSXY'];
    if strcmp(datatype,'TE_Rho_Phase')
        fprintf(fileID,'%s %s\n','# ',header);                           % header
        comment = 'Period(s) Station Code Stat_Lat Stat_Lon X(m) Y(m) Z(m) Component Real Imag Error';
        fprintf(fileID,'%s %s\n','# ',comment);                          % another header
        comment = 'TE_Rho_Phase';
        fprintf(fileID,'%s %s\n','> ',comment);                  % component
        fprintf(fileID,'%s %s\n','> ',AllData.signstr);                  % Sign string
        fprintf(fileID,'%s %s\n','> ',units);                    % Units
        fprintf(fileID,'%s %6.3f\n','> ',cord.orientation);      % Orientation
        fprintf(fileID,'%s %5.2f %5.2f\n','> ',cord.origin(1:2));% Origin
        fprintf(fileID,'%s %d %d\n','> ',nfreq,nobs);            % Freq and observation points
        
        % Full Impedance
        for k = 1:nobs
            for j = 1:nfreq
                fprintf(fileID,'%12.6E ',T(j)); % Period
                fprintf(fileID,'%s %8.3f %8.3f ',Stat.code(k,:),Stat.lat(k),Stat.lon(k)); % receiver
                fprintf(fileID,'%12.3f %12.3f %12.3f ',cord.x(k),cord.y(k),cord.z(k)); % receiver x,y,z
                fprintf(fileID,'%s %15.6E %15.6E \n',comp(1,:),AllData.data(k,1,j),AllData.err(k,1,j)); % data
                fprintf(fileID,'%12.6E ',T(j)); % Period
                fprintf(fileID,'%s %8.3f %8.3f ',Stat.code(k,:),Stat.lat(k),Stat.lon(k)); % receiver
                fprintf(fileID,'%12.3f %12.3f %12.3f ',cord.x(k),cord.y(k),cord.z(k)); % receiver x,y,z
                fprintf(fileID,'%s %15.6E %15.6E \n',comp(2,:),AllData.data(k,2,j),AllData.err(k,2,j)); % data
            end
        end
    end
    
    comp = ['RHOYX';'PHSYX'];
    if strcmp(datatype,'TM_Rho_Phase')
        fprintf(fileID,'%s %s\n','# ',header);                           % header
        comment = 'Period(s) Station Code Stat_Lat Stat_Lon X(m) Y(m) Z(m) Component Real Imag Error';
        fprintf(fileID,'%s %s\n','# ',comment);                          % another header
        comment = 'TM_Rho_Phase';
        fprintf(fileID,'%s %s\n','> ',comment);                  % component
        fprintf(fileID,'%s %s\n','> ',AllData.signstr);                  % Sign string
        fprintf(fileID,'%s %s\n','> ',units);                    % Units
        fprintf(fileID,'%s %6.3f\n','> ',cord.orientation);      % Orientation
        fprintf(fileID,'%s %5.2f %5.2f\n','> ',cord.origin(1:2));% Origin
        fprintf(fileID,'%s %d %d\n','> ',nfreq,nobs);            % Freq and observation points
        
        % Full Impedance
        for k = 1:nobs
            for j = 1:nfreq
                fprintf(fileID,'%12.6E ',T(j)); % Period
                fprintf(fileID,'%s %8.3f %8.3f ',Stat.code(k,:),Stat.lat(k),Stat.lon(k)); % receiver
                fprintf(fileID,'%12.3f %12.3f %12.3f ',cord.x(k),cord.y(k),cord.z(k)); % receiver x,y,z
                fprintf(fileID,'%s %15.6E %15.6E \n',comp(1,:),AllData.data(k,1,j),AllData.err(k,1,j)); % data
                fprintf(fileID,'%12.6E ',T(j)); % Period
                fprintf(fileID,'%s %8.3f %8.3f ',Stat.code(k,:),Stat.lat(k),Stat.lon(k)); % receiver
                fprintf(fileID,'%12.3f %12.3f %12.3f ',cord.x(k),cord.y(k),cord.z(k)); % receiver x,y,z
                fprintf(fileID,'%s %15.6E %15.6E \n',comp(2,:),AllData.data(k,2,j),AllData.err(k,2,j)); % data
            end
        end
    end
end

status = fclose(fileID);
end
%%