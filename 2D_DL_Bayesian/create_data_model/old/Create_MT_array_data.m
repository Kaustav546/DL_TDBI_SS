clc; close all; clear; format long

fname = 'Data_RMT.dat';
datatype{1} = 'TE_Impedance';
datatype{2} = 'TM_Impedance';


% 'OFF_DIAGONAL_IMPEDANCE','IMPEDANCE','IMPEDANCE_TIPPER','OFF_DIAGONAL_RHO_PHASE','PHASE_TENSOR','TIPPER'
scale = 1;

% Minimum period      Minimum Period 
a1 = 4.0e-6;            a2 = 0.01;              

% Generate stations in a Mesh Form, locations in mts. x along North
y = -100:10:100; %y = y-0.5*2.5;
y = y * scale;  

T = logspace(log10(a1), log10(a2), 13);
nperiod = length(T);

%% compute stations
for j = 1:length(y)
    cord.x(j,1) = 0; cord.y(j,1) = y(j);  cord.z(j,1) = 0;
end
%%
header = 'MT Data written by Arun Singh';
AllData.data = zeros(length(y),4,nperiod);
AllData.err = zeros(length(y),4,nperiod);
AllData.signstr = 'exp(-i\omega t)';
cord.orientation = 0;
cord.origin = [0 0];

WriteFullData2D_MT(fname, AllData, T, cord, [], [], [], datatype);