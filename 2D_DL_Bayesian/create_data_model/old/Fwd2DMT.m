close all; clear; clc;

% Constant Parameters
CData.nzAir = 10;
CData.AirReg = 1.0E+10;
CData.itotal = 1;

% Read the model in the given data file
[M1, CData] = ReadModel_MT('3layer_model_TM_aniso.dat', CData);
% Read Data
[CData, MT] = Read_Data_MT('3layer_3_noise.dat', CData);

% Call the transformations &/ Interpolation Matrix
CData = InterpolantMatrix_TE(M1, CData);
CData = InterpolantMatrix_TM(M1, CData);

tic
dobs = Forward_MT(M1,CData);
toc

CData.nid(1:CData.MT.nobs,1,1:CData.MT.nfreq) = 1;     % CData.nid(1:19,1,9:17) = 2; 
CData.nid(1:CData.MT.nobs,2,1:CData.MT.nfreq) = 2;     % CData.nid(1:19,2,9:17) = 4;  
CData.MT.id = ones(size(dobs.data));

% make a copy of the data
dpure = dobs;

dobs.err(:,1:2,1:end) = 0.03 * abs(dobs.data(:,1:2,1:end));
Write_Data_MT('3layer_pure.dat', dobs, CData);

% Data with only the noise
dobs.data(:,1,1:end) = dpure.data(:,1,1:end) + .03*randn(size(dpure.data(:,1,1:end))) .* dpure.data(:,1,1:end);
dobs.data(:,2,1:end) = dpure.data(:,2,1:end) + .03*randn(size(dpure.data(:,2,1:end))) .* dpure.data(:,2,1:end);
dobs.err(:,1,1:end) = 0.03 * abs(dobs.data(:,1,1:end));
dobs.err(:,2,1:end) = 0.03 * abs(dobs.data(:,2,1:end));
Write_Data_MT('3layer_3pct_noise_new.dat', dobs, CData);


% Data with the static shift
c_elements = 0 + 0.5 * randn(CData.MT.nobs,2);
c_elements = c_elements/2;

figure
subplot(2,1,1)
plot(1:CData.MT.nobs, (c_elements(:,1)), 'ok');
subplot(2,1,2)
plot(1:CData.MT.nobs, (c_elements(:,2)), 'ok');

for j = 1:CData.MT.nfreq
    dobs.data(:,1,j) = dpure.data(:,1,j) .* 10.^c_elements(:,1);
    dobs.data(:,2,j) = dpure.data(:,2,j) .* 10.^c_elements(:,2);
end
dobs.data(:,1,1:end) = dobs.data(:,1,1:end) + .03*randn(size(dobs.data(:,1,1:end))) .* dobs.data(:,1,1:end);
dobs.data(:,2,1:end) = dobs.data(:,2,1:end) + .03*randn(size(dobs.data(:,2,1:end))) .* dobs.data(:,2,1:end);
dobs.err(:,1,1:end) = 0.03 * abs(dobs.data(:,1,1:end));
dobs.err(:,2,1:end) = 0.03 * abs(dobs.data(:,2,1:end));
Write_Data_MT('3layer_Static_3pct_noise.dat', dobs, CData);


save('3layer_celements.mat','c_elements')