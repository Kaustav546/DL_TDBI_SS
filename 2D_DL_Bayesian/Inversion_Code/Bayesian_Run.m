clc;     clear all;      close all; %format short

global EFDO

% Work in the folder of this script, so the relative file names below are found
if ~isempty(mfilename), cd(fileparts(mfilename('fullpath'))); end

% Add Path of the Folders and all the subfolders having all the subrouitnes
% restoredefaultpath
subroutinefolder = '2D_MT';
addpath(genpath([pwd,'/',subroutinefolder]));

CData = GetDefaultParameters();

folder_name = '4_block_data_Z_64_stat';     mkdir(folder_name);
destination_folder = fullfile(pwd, folder_name);

CData.data_mt = '4_block_data_Z_64_stat.dat';         % Data file MT
CData.data_dc = ' .dat';            % Data file DC
CData.model_file = 'DL_model_revised.dat';                   % Initial Guess Model
CData.LogFile = 'LogFile.dat';
CData.temperature_swap_file = 'Temperature_swap.dat';

% see which data needs to be inverted
CData.inversion_method = 'MT';

% Read Initial Guess Model for Inversion, read and store the models
% separately due to the issue of Air grids in the MT model for TE mode.
M1 = []; M2 = []; 
EFDO = [];

if strcmpi(CData.inversion_method,'MT') || strcmpi(CData.inversion_method,'MT_DC')
    [M1, CData] = ReadModel_MT(CData.model_file, CData);
    % read the MT data
    [CData, dobs.MT]  = Read_Data_MT(CData.data_mt, CData);

    % read the Inversion Parameters
    CData = ParameterCell(M1, CData, 'MT');

    % Call Transformations &/ Interpolation Matrix only for the FD based
    % forward modelling
    if CData.DL_based_FWD == true
        % EFDO surrogate (Python module, see EFDO_predictor.py)
        fprintf('%s','loading EFDO network ....... ');
        EFDO = load_EFDO();
        fprintf('%s\n','done ');
    else
        CData = InterpolantMatrix_TE(M1, CData);
        CData = InterpolantMatrix_TM(M1, CData);
    end
end


if strcmpi(CData.inversion_method,'DC') || strcmpi(CData.inversion_method,'MT_DC')
    [M2, CData] = ReadModel_DC(CData.model_file, CData);
    % read the DC data
    [CData, dobs.DC]  = Read_Data_DC(CData.data_dc, CData);
     % read the Inversion Parameters for DC case
    CData = ParameterCell(M2, CData, 'DC');
end

if CData.DL_based_FWD == true
    % overwritting the CData.zind that was formed in the Parameter cell so
    % that the interpolated model is 64 x 32
    % CData.zind = M1.z(CData.nzAir+1:CData.nzAir+64) + 0.5*M1.c(CData.nzAir+1:CData.nzAir+64);
    % CData.yind = M1.y(11:end-11) + 0.5*M1.b(11:end-10);
    CData.zind = M1.z(CData.nzAir+1:CData.nzAir+32) + 0.5*M1.c(CData.nzAir+1:CData.nzAir+32);
    CData.yind = M1.y(10:end-10) + 0.5*M1.b(10:end-9);

    % Use the main coordinates, always fixed
    CData.MT.cord.ymain = -126000 : 4000 : 126000;
end

% Form Cd Inv matrix
CData = FormCdInv(dobs, CData);

% initialise the chain or restart from the existing chain, if it exists
[model_m0, model_LF0, data_sigma, dHat0, data_static, results_all,...
    CData, nsteps_done] = initialise_chain(CData);
if nsteps_done == 0; clear results_all; end

% start the main RJ-MCMC step
fprintf('%s \n','MCMC Procedure Starts ');
% save("CData.mat","CData");
% save("M1.mat","M1");
fid = fopen(CData.LogFile,'w+');
swapCount = []; 

fprintf('%s \n','Re-reading the parameters again ');
CData = GetDefaultParameters(CData);
tic
for is = nsteps_done+1:CData.nsteps
    hiercal_bayesian = CData.hiercal_bayesian;
    static_bayesian = CData.static_bayesian;
    tic   % start time here
 
    for ic = 1:CData.nChains
        
        % Pick LF0 and model0 after parallel tempering, if possible
        model0 = model_m0{ic};    LF0 = model_LF0{ic};   
        sigma = data_sigma{ic};   dHat = dHat0{ic};     
        static = data_static{ic};
        [Samples, model0, LF0, nrms, sigma, static, dHat,prob,lerr] = ...
            Bay_hier_static(model0, LF0, sigma, static, dHat, dobs, ...
            M1, M2, CData, ic);
        
        % update the models and likehood
        model_m0{ic} = model0;     model_LF0{ic} = LF0; 
        data_sigma{ic} = sigma;    dHat0{ic} = dHat;          
        nRMS0{ic} = nrms;          data_static{ic} = static;
        
        % Let us store the last results only, we will keep updating the
        % results.
        results_all(ic,is) = Samples;
    end
    
    [~] = print_info(CData, results_all(:,is), nRMS0, model_m0, ...
         data_sigma, is, fid);
    toc   % end time here

    % save the chain
    [~] = save_chain(results_all, is, CData, swapCount, M1, M2, ...
    dobs, destination_folder);

    if mod(is,2) == 0
        try
            disp("✅ Using the GPU");
            g = gpuDevice;
            used = g.TotalMemory - g.AvailableMemory;
            fprintf('\n[GPU Memory Utilization]\n');
            fprintf('Total GPU Memory     : %.2f GB\n', g.TotalMemory / 1e9);
            fprintf('Available GPU Memory : %.2f GB\n', g.AvailableMemory / 1e9);
            fprintf('Used GPU Memory      : %.2f GB\n\n', used / 1e9);
        catch
            disp("✅ Using the CPU");
        end
    end

    % Begin parallel tempering we will flip the model and likelihood
    if any(CData.temperature > 1)
        [model_LF0, model_m0, data_sigma, data_static, dHat0, swapC] = ...
            swap_temperatures(model_LF0, model_m0, data_sigma, ...
            data_static, dHat0, CData);
        swapCount{is} = swapC;
    end
end
toc
fclose(fid);
fprintf('%s \n','MCMC Procedure Ends ');
restoredefaultpath

