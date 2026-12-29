function status = Write_Data_MT(fname, dcomp, CData)
% Write full Data according to the data types to the Output file fname.
% missing components will not be written from the file

fileID = fopen(fname,'w');

if isempty(CData)   % just checking
    fprintf('%s \n',' ** empty argument for WriteFullData ** ');
    fprintf('%s \n',' ** Please cgeck ** ');
    status = 'empty';    return
end
if (~isfield(CData.MT.cord,'x') || ~isfield(CData.MT.cord,'y'))
    fprintf('%s \n',' ** Empty Field for station coordinates ** ');
    fprintf('%s \n',' ** Provide at least x and y coordinates on the stations ** ');
    status = 'empty';    return
end

nfreq = length(CData.MT.T);      nobs = length(CData.MT.cord.x);        % [x, y, z] coordinates;

if ~isfield(CData.MT.cord,'z')
    CData.MT.cord.z(1:nobs,1) = 0;        % No topography
end
if ~isfield(CData.MT,'header')            % No header is provided here
    CData.MT.header = 'Synthetic 3D MT data written in Matlab by {AP3DMT-2015}';
end
if ~isfield(CData.MT,'signstr')           % No sign is provided here
    CData.MT.signstr = 'exp(+i\omega t)';
end
if ~isfield(CData.MT,'typeUnits')         % No units is provided here
    CData.MT.typeUnits = '[V/m]/[T]';
end
if ~isfield(CData.MT,'orientation')       % No orientation is provided here
    CData.MT.orientation = 0.0;
end
if ~isfield(CData.MT,'origin')            % No origin is provided here
    CData.MT.origin = [0 0 0];
end
CData.MT.origin = [0 0];
if ~isfield(CData.MT.Stat,'code')
    for i = 1:nobs
        CData.MT.Stat.code(i,:) = sprintf('%03d',i);
    end 
else
    CData.MT.Stat.code = char(CData.MT.Stat.code);
end
if ~isfield(CData.MT.Stat,'lat')
    CData.MT.Stat.lat(1:nobs) = 0;
end
if ~isfield(CData.MT.Stat,'lon')
    CData.MT.Stat.lon(1:nobs) = 0;
end

% In case we want to check file writting
if isempty(dcomp)   % just checking
    dcomp.data(nobs,6,nfreq) = 0.0;
    dcomp.err(nobs,6,nfreq) = 0.0;
end
if ~isfield(dcomp,'data')            % No data is provided here
    dcomp.data(nobs,6,nfreq) = 0.0;
end
if ~isfield(dcomp,'err')             % No error is provided here
    dcomp.err(nobs,6,nfreq) = 1.0E+15;
end

% Reconverting to the old units, final output
for i = 1:CData.MT.NoofDataTypes
    datatype = strtrim(char(CData.MT.datatype{i}));
    switch(datatype)
        case {'Off_Diagonal_Impedance','Full_Impedance','TE_Impedance','TM_Impedance'}
            if CData.MT.factor2 ~= 1
                dcomp.data(:,1:4,:) = CData.MT.factor2 * dcomp.data(:,1:4,:);
                dcomp.err(:,1:4,:) = CData.MT.factor2 * dcomp.err(:,1:4,:);
            end
        case {'Off_Diagonal_Rho_Phase','TE_Rho_Phase','TM_Rho_Phase'}
            if strcmp(CData.rho,'log10')
                dcomp.data(:,1,:) = 10.^(dcomp.data(:,1,:));
                dcomp.data(:,3,:) = 10.^(dcomp.data(:,3,:));
                dcomp.err(:,1,:) = 10.^(dcomp.err(:,1,:));
                dcomp.err(:,3,:) = 10.^(dcomp.err(:,3,:));
            end
    end
end

for id = 1:CData.MT.NoofDataTypes
    
    typeUnits = strtrim(char(CData.MT.typeUnits{id}));
    datatype = strtrim(char(CData.MT.datatype{id}));
    comment = char(CData.MT.lineinfo{id});
    comp = char(CData.MT.comp{id});
    Nfreq = char(CData.MT.Nfreq{id});
    Nobs = char(CData.MT.Nobs{id});

    switch(datatype)
        case 'Off_Diagonal_Impedance'
            fprintf(fileID,'%s %s\n','# ',CData.MT.header);             % header
            fprintf(fileID,'%s %s\n','# ',comment);                  % another header
            fprintf(fileID,'%s %s\n','> ',datatype);                 % component
            fprintf(fileID,'%s %s\n','> ',CData.MT.signstr);            % Sign string
            fprintf(fileID,'%s %s\n','> ',typeUnits);                % Units
            fprintf(fileID,'%s %6.3f\n','> ',CData.MT.orientation);     % Orientation
            fprintf(fileID,'%s %8.3f %8.3f \n','> ',CData.MT.origin(1:2));    % Origin
            fprintf(fileID,'%s %d %d\n','> ',Nfreq,Nobs);            % Freq and observation points
            for k = 1:nobs
                for j = 1:nfreq
                    for i = 1:2
                        if CData.MT.id(k,i+1,j) == 1
                            fprintf(fileID,'%12.6E ',CData.MT.T(j)); % Period
                            fprintf(fileID,'%s %8.3f %8.3f ',CData.MT.Stat.code(k,:),CData.MT.Stat.lat(k,:),CData.MT.Stat.lon(k,:));    % receiver
                            fprintf(fileID,'%12.3f %12.3f %12.3f ',CData.MT.cord.x(k,:),CData.MT.cord.y(k,:),CData.MT.cord.z(k,:));     % receiver x,y,z
                            if CData.MT.conjugate == 1   % Data is complex conjugate
                                fprintf(fileID,'%s %15.6E %15.6E %15.6E\n',comp(i,:),real(dcomp.data(k,i+1,j)),-imag(dcomp.data(k,i+1,j)),dcomp.err(k,i+1,j)); % data
                            else
                                fprintf(fileID,'%s %15.6E %15.6E %15.6E\n',comp(i,:),real(dcomp.data(k,i+1,j)),imag(dcomp.data(k,i+1,j)),dcomp.err(k,i+1,j));  % data
                            end
                        end
                    end
                end
            end
        case 'Full_Impedance'           
            fprintf(fileID,'%s %s\n','# ',CData.MT.header);             % header
            fprintf(fileID,'%s %s\n','# ',comment);                  % another header
            fprintf(fileID,'%s %s\n','> ',datatype);                 % component
            fprintf(fileID,'%s %s\n','> ',CData.MT.signstr);            % Sign string
            fprintf(fileID,'%s %s\n','> ',typeUnits);                % Units
            fprintf(fileID,'%s %6.3f\n','> ',CData.MT.orientation);     % Orientation
            fprintf(fileID,'%s %8.3f %8.3f \n','> ',CData.MT.origin(1:2));    % Origin
            fprintf(fileID,'%s %d %d\n','> ',Nfreq,Nobs);            % Freq and observation points
            for k = 1:nobs
                for j = 1:nfreq
                    for i = 1:4
                        if CData.MT.id(k,i,j) == 1
                            fprintf(fileID,'%12.6E ',CData.MT.T(j)); % Period
                            fprintf(fileID,'%s %8.3f %8.3f ',CData.MT.Stat.code(k,:),CData.MT.Stat.lat(k,:),CData.MT.Stat.lon(k,:)); % receiver
                            fprintf(fileID,'%12.3f %12.3f %12.3f ',CData.MT.cord.x(k,:),CData.MT.cord.y(k,:),CData.MT.cord.z(k,:));     % receiver x,y,z
                            if CData.MT.conjugate == 1   % Data is complex conjugate
                                fprintf(fileID,'%s %15.6E %15.6E %15.6E\n',comp(i,:),real(dcomp.data(k,i,j)),-imag(dcomp.data(k,i,j)),dcomp.err(k,i,j)); % data
                            else
                                fprintf(fileID,'%s %15.6E %15.6E %15.6E\n',comp(i,:),real(dcomp.data(k,i,j)),imag(dcomp.data(k,i,j)),dcomp.err(k,i,j)); % data
                            end
                        end
                    end
                end
            end
        case {'Off_Diagonal_Rho_Phase','Phase_Tensor'}
            fprintf(fileID,'%s %s\n','# ',CData.MT.header);             % header
            fprintf(fileID,'%s %s\n','# ',comment);                  % another header
            fprintf(fileID,'%s %s\n','> ',datatype);                 % component
            fprintf(fileID,'%s %s\n','> ',CData.MT.signstr);            % Sign string
            fprintf(fileID,'%s %s\n','> ',typeUnits);                % Units
            fprintf(fileID,'%s %6.3f\n','> ',CData.MT.orientation);     % Orientation
            fprintf(fileID,'%s %8.3f %8.3f \n','> ',CData.MT.origin(1:2));    % Origin
            fprintf(fileID,'%s %d %d\n','> ',Nfreq,Nobs);            % Freq and observation points
            for k = 1:nobs
                for j = 1:nfreq
                    for i = 1:4
                        if CData.MT.id(k,i,j) == 1
                            fprintf(fileID,'%12.6E ',CData.MT.T(j)); % Period
                            fprintf(fileID,'%s %8.3f %8.3f ',CData.MT.Stat.code(k,:),CData.MT.Stat.lat(k,:),CData.MT.Stat.lon(k,:)); % receiver
                            fprintf(fileID,'%12.3f %12.3f %12.3f ',CData.MT.cord.x(k,:),CData.MT.cord.y(k,:),CData.MT.cord.z(k,:));     % receiver x,y,z
                            fprintf(fileID,'%s %15.6E %15.6E \n',comp(i,:),dcomp.data(k,i,j),dcomp.err(k,i,j)); % data
                        end
                    end
                end
            end
        case 'Full_Vertical_Components'
            fprintf(fileID,'%s %s\n','# ',CData.MT.header);             % header
            fprintf(fileID,'%s %s\n','# ',comment);                  % another header
            fprintf(fileID,'%s %s\n','> ',datatype);                 % component
            fprintf(fileID,'%s %s\n','> ',CData.MT.signstr);            % Sign string
            fprintf(fileID,'%s %s\n','> ',typeUnits);                % Units
            fprintf(fileID,'%s %6.3f\n','> ',CData.MT.orientation);     % Orientation
            fprintf(fileID,'%s %8.3f %8.3f \n','> ',CData.MT.origin(1:2));    % Origin
            fprintf(fileID,'%s %d %d\n','> ',Nfreq,Nobs);            % Freq and observation points
            for k = 1:nobs
                for j = 1:nfreq
                    for i = 1:2
                        if CData.MT.id(k,i+4,j) == 1
                            fprintf(fileID,'%12.6E ',CData.MT.T(j,:)); % Period
                            fprintf(fileID,'%s %8.3f %8.3f ',CData.MT.Stat.code(k,:),CData.MT.Stat.lat(k,:),CData.MT.Stat.lon(k,:)); % receiver
                            fprintf(fileID,'%12.3f %12.3f %12.3f ',CData.MT.cord.x(k,:),CData.MT.cord.y(k,:),CData.MT.cord.z(k,:)); % receiver x,y,z
                            if CData.MT.conjugate == 1   % Data is complex conjugate
                                fprintf(fileID,'%s %15.6E %15.6E %15.6E\n',comp(i,:),real(dcomp.data(k,i+4,j)),-imag(dcomp.data(k,i+4,j)),dcomp.err(k,i+4,j)); % data
                            else
                                fprintf(fileID,'%s %15.6E %15.6E %15.6E\n',comp(i,:),real(dcomp.data(k,i+4,j)),imag(dcomp.data(k,i+4,j)),dcomp.err(k,i+4,j)); % data
                            end
                        end
                    end
                end
            end
        case 'TE_Impedance'
            fprintf(fileID,'%s %s\n','# ',CData.MT.header);             % header
            fprintf(fileID,'%s %s\n','# ',comment);                  % another header
            fprintf(fileID,'%s %s\n','> ',datatype);                 % component
            fprintf(fileID,'%s %s\n','> ',CData.MT.signstr);            % Sign string
            fprintf(fileID,'%s %s\n','> ',typeUnits);                % Units
            fprintf(fileID,'%s %6.3f\n','> ',CData.MT.orientation);     % Orientation
            fprintf(fileID,'%s %8.3f %8.3f \n','> ',CData.MT.origin(1:2));    % Origin
            fprintf(fileID,'%s %d %d\n','> ',Nfreq,Nobs);            % Freq and observation points
            for k = 1:nobs
                for j = 1:nfreq
                    for i = 1
                        if CData.MT.id(k,i,j) == 1
                            fprintf(fileID,'%12.6E ',CData.MT.T(j)); % Period
                            fprintf(fileID,'%s %8.3f %8.3f ',CData.MT.Stat.code(k,:),CData.MT.Stat.lat(k,:),CData.MT.Stat.lon(k,:));    % receiver
                            fprintf(fileID,'%12.3f %12.3f %12.3f ',CData.MT.cord.x(k,:),CData.MT.cord.y(k,:),CData.MT.cord.z(k,:));     % receiver x,y,z
                            if CData.MT.conjugate == 1   % Data is complex conjugate
                                fprintf(fileID,'%s %15.6E %15.6E %15.6E %4d\n',comp(i,:),real(dcomp.data(k,i,j)),-imag(dcomp.data(k,i,j)),dcomp.err(k,i,j), CData.nid(k,i,j)); % data
                            else
                                fprintf(fileID,'%s %15.6E %15.6E %15.6E %4d\n',comp(i,:),real(dcomp.data(k,i,j)),imag(dcomp.data(k,i,j)),dcomp.err(k,i,j), CData.nid(k,i,j)); % data
                            end
                        end
                    end
                end
            end
         case 'TM_Impedance'
            fprintf(fileID,'%s %s\n','# ',CData.MT.header);             % header
            fprintf(fileID,'%s %s\n','# ',comment);                  % another header
            fprintf(fileID,'%s %s\n','> ',datatype);                 % component
            fprintf(fileID,'%s %s\n','> ',CData.MT.signstr);            % Sign string
            fprintf(fileID,'%s %s\n','> ',typeUnits);                % Units
            fprintf(fileID,'%s %6.3f\n','> ',CData.MT.orientation);     % Orientation
            fprintf(fileID,'%s %8.3f %8.3f \n','> ',CData.MT.origin(1:2));    % Origin
            fprintf(fileID,'%s %d %d\n','> ',Nfreq,Nobs);            % Freq and observation points
            for k = 1:nobs
                for j = 1:nfreq
                    for i = 1
                        if CData.MT.id(k,+1,j) == 1
                            fprintf(fileID,'%12.6E ',CData.MT.T(j)); % Period
                            fprintf(fileID,'%s %8.3f %8.3f ',CData.MT.Stat.code(k,:),CData.MT.Stat.lat(k,:),CData.MT.Stat.lon(k,:));    % receiver
                            fprintf(fileID,'%12.3f %12.3f %12.3f ',CData.MT.cord.x(k,:),CData.MT.cord.y(k,:),CData.MT.cord.z(k,:));     % receiver x,y,z
                            if CData.MT.conjugate == 1   % Data is complex conjugate
                                fprintf(fileID,'%s %15.6E %15.6E %15.6E %4d\n',comp(i,:),real(dcomp.data(k,i+1,j)),-imag(dcomp.data(k,i+1,j)),dcomp.err(k,i+1,j),CData.nid(k,i,j)); % data
                            else
                                fprintf(fileID,'%s %15.6E %15.6E %15.6E %4d\n',comp(i,:),real(dcomp.data(k,i+1,j)),imag(dcomp.data(k,i+1,j)),dcomp.err(k,i+1,j),CData.nid(k,i+1,j)); % data
                            end
                        end
                    end
                end
            end
            
        case 'TE_Rho_Phase'
            fprintf(fileID,'%s %s\n','# ',CData.MT.header);             % header
            fprintf(fileID,'%s %s\n','# ',comment);                  % another header
            fprintf(fileID,'%s %s\n','> ',datatype);                 % component
            fprintf(fileID,'%s %s\n','> ',CData.MT.signstr);            % Sign string
            fprintf(fileID,'%s %s\n','> ',typeUnits);                % Units
            fprintf(fileID,'%s %6.3f\n','> ',CData.MT.orientation);     % Orientation
            fprintf(fileID,'%s %8.3f %8.3f \n','> ',CData.MT.origin(1:2));    % Origin
            fprintf(fileID,'%s %d %d\n','> ',Nfreq,Nobs);            % Freq and observation points
            for k = 1:nobs
                for j = 1:nfreq
                    for i = 1:2
                        if CData.MT.id(k,i,j) == 1
                            fprintf(fileID,'%12.6E ',CData.MT.T(j)); % Period
                            fprintf(fileID,'%s %8.3f %8.3f ',CData.MT.Stat.code(k,:),CData.MT.Stat.lat(k,:),CData.MT.Stat.lon(k,:));    % receiver
                            fprintf(fileID,'%12.3f %12.3f %12.3f ',CData.MT.cord.x(k,:),CData.MT.cord.y(k,:),CData.MT.cord.z(k,:));     % receiver x,y,z
                            fprintf(fileID,'%s %15.6E %15.6E \n',comp(i,:),dcomp.data(k,i,j),dcomp.err(k,i,j)); % data
                        end
                    end
                end
            end
        case 'TM_Rho_Phase'
            fprintf(fileID,'%s %s\n','# ',CData.MT.header);             % header
            fprintf(fileID,'%s %s\n','# ',comment);                  % another header
            fprintf(fileID,'%s %s\n','> ',datatype);                 % component
            fprintf(fileID,'%s %s\n','> ',CData.MT.signstr);            % Sign string
            fprintf(fileID,'%s %s\n','> ',typeUnits);                % Units
            fprintf(fileID,'%s %6.3f\n','> ',CData.MT.orientation);     % Orientation
            fprintf(fileID,'%s %8.3f %8.3f \n','> ',CData.MT.origin(1:2));    % Origin
            fprintf(fileID,'%s %d %d\n','> ',Nfreq,Nobs);            % Freq and observation points
            for k = 1:nobs
                for j = 1:nfreq
                    for i = 1:2
                        if CData.MT.id(k,i,j) == 1
                            fprintf(fileID,'%12.6E ',CData.MT.T(j)); % Period
                            fprintf(fileID,'%s %8.3f %8.3f ',CData.MT.Stat.code(k,:),CData.MT.Stat.lat(k,:),CData.MT.Stat.lon(k,:));    % receiver
                            fprintf(fileID,'%12.3f %12.3f %12.3f ',CData.MT.cord.x(k,:),CData.MT.cord.y(k,:),CData.MT.cord.z(k,:));     % receiver x,y,z
                            fprintf(fileID,'%s %15.6E %15.6E \n',comp(i,:),dcomp.data(k,i+2,j),dcomp.err(k,i+2,j)); % data
                        end
                    end
                end
            end
    end
end
status = fclose(fileID);
end