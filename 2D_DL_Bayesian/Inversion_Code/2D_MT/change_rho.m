function [lerr, model, CData, indx] = change_rho(model, CData)
% select which node has to be updated
indx = randi([1, size(model,1)],1);
temp = model(indx, 3) + randn * CData.sigma_rho;
% No clamping: out-of-prior proposals are rejected. The proposed value is
% returned even when out of bounds, because the delayed-rejection stage
% needs it; the caller never accepts it when lerr == 0.
model(indx, 3) = temp;
if temp < CData.min_res_log || temp > CData.max_res_log
    lerr = 0;
else
    lerr = 1;
end
end