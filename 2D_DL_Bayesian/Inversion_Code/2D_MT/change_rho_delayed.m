function [lerr, model, CData] = change_rho_delayed(model, CData, indx)
% select which node has to be updated
temp = model(indx, 3) + randn * CData.sigma_rho_delayed;
if temp < CData.min_res_log || temp > CData.max_res_log
    % change not accepted
    lerr = 0;
else
    % change is accepted
    model(indx, 3) = temp;
    lerr = 1;
end
end