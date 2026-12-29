function dHat = Fwd_response(M1, M2, model, Para, CData)

global EFDO

iota = sqrt(-1);
if CData.logdomain == true
    model(:,2) = 10.^model(:,2);
end
model(:,1) = model(:,1) * CData.scale;

if strcmpi(CData.mapping_method, 'vornoni')
    % All things are in mts, 
    rho = griddata(model(:,1), model(:,2), model(:,3), CData.Yq, CData.Zq, 'nearest');
else
    % i need to have the interpolation and then natural neighbour
    % All things are in mts, 
    x_corners = [0, 0, M1.z(end), M1.z(end)]';
    y_corners = [M1.y(1), M1.y(end), M1.y(1), M1.y(end)]';
    rho_corners = [log10(100), log10(100), log10(100), log10(100)]';
    model = [model; [y_corners x_corners rho_corners]];
    rho = griddata(model(:,1), model(:,2), model(:,3), CData.Yq, CData.Zq, 'natural');
end

if strcmpi(CData.inversion_method,'mt') || strcmpi(CData.inversion_method,'mt_dc')
    if CData.DL_based_FWD == true

        % resize the resistivity matrix so that it can be used for mapping;
        if size(rho,1) == 64 && size(rho,2) == 32
            rho = imresize(rho, [64 64], 'nearest');
        end

        % Convert input to numpy array and pass as log10 conductivity
        % transpose
        input_np = py.numpy.array(-rho');  
         
        out = EFDO.run_prediction(input_np);

        % Convert back to MATLAB array
        out_mat = double(py.numpy.asfortranarray(out));

        dHat.MT.data(:,1,:) = squeeze(out_mat(:,:,1))';
        dHat.MT.data(:,3,:) = squeeze(out_mat(:,:,2))';
        dHat.MT.data(:,2,:) = squeeze(out_mat(:,:,3))';
        dHat.MT.data(:,4,:) = squeeze(out_mat(:,:,4))' + 180;

        % set missing components as zero
        if CData.MT.datatype_complex == 1
            % i need to convert the data to TE-TM impedance
            for j = 1:CData.MT.nfreq
                f = (CData.MT.omega(j) * CData.mu0);
                dHat.MT.data(:,1,j) = sqrt(f * 10.^(squeeze(dHat.MT.data(:,1,j)))) .* exp(iota * squeeze(dHat.MT.data(:,2,j))*pi/180);
                dHat.MT.data(:,2,j) = -sqrt(f * 10.^(squeeze(dHat.MT.data(:,3,j)))) .* exp(iota * squeeze(dHat.MT.data(:,4,j))*pi/180);
            end
            dHat.MT.data = conj(dHat.MT.data);
            % we need to perform linear interpolation also in case the stations are not
            % the same as given in the main file
            if CData.interpolation_required
                dHat.MT.data = interp1(CData.MT.cord.ymain, dHat.MT.data, CData.MT.cord.y);
            end
            dHat.MT.data(:,1:2,:) = CData.MT.id(:,1:2,:) .* dHat.MT.data(:,1:2,:);
        else
            dHat.MT.data = CData.MT.id(:,1:4,:) .* dHat.MT.data;   % put zeros for missing components
        end
    else
        % Fit back the resistivity matrix into the main model for computing FWD
        % response; the rho is log(resistivity) hence passed as
        % log(conductivity);
        [M1, M2, CData] = FitBackReg(CData, M1, M2, -rho);

        % Compute and store the FWD response
        dpred = Forward_MT_Efficient(M1, CData);
        dHat.MT.data = dpred.data;
    end
end

if strcmpi(CData.inversion_method,'dc') || strcmpi(CData.inversion_method,'mt_dc')
    dpred = Forward_DC(M2, Para, CData);
    % dpred = DCR_fwd(M2, CData);
    dpred = real(log10(dpred));
    % In case we have a non-zeros imaginary component
    % dpred(imag(dpred)~=0) = real(dpred);
    dHat.DC.data = dpred;	
end
end

function dobs = Forward_DC(M2, Para, CData)
% Para = get_2_5Dpara(CData.srcloc, M1.b, M1.c, [], 4, CData.recloc, CData.srcnum);
% compute the necassary corrections as required
% b = calcRHS_2_5(M2.b, M2.c, CData.srcloc);
b = boundary_correction_2_5(M2.b, M2.c, M2.reg, CData.srcloc, Para.k, Para.g);
Para.b = b;

dobs = dcfw2_5D(M2.reg, Para);

dobs = dobs.* CData.geom_factor;

end

function [M1, M2, CData] = FitBackReg(CData, M1, M2, m)
if strcmpi(CData.inversion_method,'mt') || strcmpi(CData.inversion_method,'mt_dc')
    iy1 = CData.MTpar.ily;  iy2 = CData.MTpar.iry-1;
    iz1 = CData.MTpar.iuz;  iz2 = CData.MTpar.idz-1;
    % Fit the model back in the resistivity matrix. 
    % need to convert log10 to loge values before filling them inside the
    % log(conductivity matrix)
%     fprintf('M1.reg %f, iy1:%f, iy2:%f, iz1:%f, iz2:%f\n', size(M1.reg),iy1, iy2, iz1, iz2)
%     disp(size(m))

    M1.reg(iy1:iy2,iz1:iz2) = m;

    % M1.reg(iy1:iy2,iz1:iz2) = 2.302585092994046 * m;   
    % resistivity matrix extracted for the TM mode.
    M1.regn = M1.reg(:,CData.nzAir:end);
    M1.regn(:,1) = M1.regn(:,2);
end

if strcmpi(CData.inversion_method,'dc') || strcmpi(CData.inversion_method,'mt_dc')
    iy1 = CData.DCpar.ily;   iy2 = CData.DCpar.iry-1;
    iz1 = CData.DCpar.iuz;   iz2 = CData.DCpar.idz-1;
    % Fit the model back in the resistivity matrix. log10(conductivity) is
    % passed, hence converting to linear conductivity values for the DC FWD
    % problem
    M2.reg(iy1:iy2,iz1:iz2) = 10.^m;
end
end

function plot_data(image, filename)
    f = figure('Position', [100, 100, 1000, 600]);  % <-- capture handle

    % TE Apparent Resistivity
    subplot(2, 2, 1);
    imagesc(squeeze(real(image(:,1,:)))');
    colormap('jet');
    title('TE Apparent Resistivity');
    axis image; axis off;
    colorbar;

    % TE Phase
    subplot(2, 2, 2);
    imagesc(real(squeeze(imag(image(:,1,:)))'));
    colormap('jet');
    title('TE Phase');
    axis image; axis off;
    colorbar;

    % TM Apparent Resistivity
    subplot(2, 2, 3);
    imagesc(squeeze(real(image(:,2,:)))');
    colormap('jet');
    title('TM Apparent Resistivity');
    axis image; axis off;
    colorbar;

    % TM Phase
    subplot(2, 2, 4);
    imagesc(squeeze(imag(image(:,2,:)))');
    colormap('jet');
    title('TM Phase');
    axis image; axis off;
    colorbar;

    % Save figure
    if nargin < 2
        filename = 'plot.png';  % default filename
    end
    saveas(f, filename);   % Saves as PNG
    % Or for higher quality:
    % exportgraphics(f, filename, 'Resolution', 300);
    close(f);
%     closs all;
end