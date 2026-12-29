function [lerr, model, CData, indx] = cell_move(model, CData)
% if lerr becomes false then we will not accept the
% desired change as mandated by the birth layer

% select which node has to be moved
indx = randi([1, size(model,1)],1);
y = model(indx,1) + CData.sigma_loc_y * randn * (CData.max_y-CData.min_y)/100;
z = model(indx,2) + CData.sigma_loc_z * randn * (CData.max_z-CData.min_z)/100;

% No clamping: a proposal outside the prior is rejected (clamping would put
% a point mass on the bounds). The proposed point is returned even when it
% is out of bounds, because the delayed-rejection stage needs it; the caller
% never runs the forward model or accepts it when lerr == 0.
model(indx,1) = y;    model(indx,2) = z;
if (y < CData.min_y || y > CData.max_y) || (z < CData.min_z || z > CData.max_z)
    lerr = 0;
else
    lerr = 1;
end
end