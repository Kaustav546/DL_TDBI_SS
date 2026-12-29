function [lerr, model, CData] = cell_move_delayed(model, CData, indx)
% if lerr becomes false then we will not accept the
% desired change as mandated by the birth layer

y = model(indx,1) + CData.sigma_loc_y_delayed * randn * (CData.max_y-CData.min_y)/100;
z = model(indx,2) + CData.sigma_loc_z_delayed * randn * (CData.max_z-CData.min_z)/100;
if (y < CData.min_y || y > CData.max_y) || (z < CData.min_z || z > CData.max_z)
    lerr = 0;
else
    model(indx,1) = y;   model(indx,2) = z;
    lerr = 1;
end   

end