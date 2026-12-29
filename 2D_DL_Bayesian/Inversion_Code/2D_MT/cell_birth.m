function [prob, lerr, model, CData] = cell_birth(model, CData)

if size(model,1) >= CData.maxnodes
    % no new poins can be added as we are already at the maximum limit
    lerr = 0;
    prob = 0;
    return
end
% create the new location of the layer % cc=(LA + (LB-LA) * rand(10,1));
z = CData.min_z + (CData.max_z-CData.min_z)*rand;
y = CData.min_y + (CData.max_y-CData.min_y)*rand;
% Find the nearest neighbour, in the same physical (km, km) metric that
% cell_death uses, so that birth and death are exact reverses
[indx, ~] = dsearchn(node_coords_km(model(:,1), model(:,2), CData), ...
    node_coords_km(y, z, CData));

if(CData.kernel == 0)   % Gaussian kernel
    % Find the resistivity of the nearest point
    rho = model(indx,3);
    rhop = rho + CData.sigma_rho*randn;
    % no clamping: an out-of-prior value is rejected by the check below
    prob  = log(CData.sigma_rho*sqrt(2*pi)) + (rho-rhop)^2/(2*CData.sigma_rho^2) ...
           -log(CData.max_res_log-CData.min_res_log);
    rho = rhop;
else
    % prior
    rho = CData.min_res_log + rand*(CData.max_res_log-CData.min_res_log);
    prob = 0;
end
if(rho < CData.min_res_log || rho > CData.max_res_log)
    lerr = 0;
    prob = 0;
    return
else
    % update the points and parameters in the end of the model parameter
    % vector; or can i make a random phenomena to avoid any bias
    model(end+1,:) = [y z rho];
    lerr = 1;
end
end