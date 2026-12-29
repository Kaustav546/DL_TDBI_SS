function [lerr, dist, CData] = change_distortion(dist, CData)
% select a site number for changing the distortion element
indx = randi(CData.MT.nobs, 1);
propose = rand;
if propose < 0.5
    temp = dist(indx, 1) + randn * CData.sigma_st * (CData.max_st-CData.min_st)/100;
    if temp < CData.min_st || temp > CData.max_st
        lerr = 0;
    else
        dist(indx, 1) = temp;
        lerr = 1;
    end

else
    temp = dist(indx, 2) + randn * CData.sigma_st * (CData.max_st-CData.min_st)/100;
    if temp < CData.min_st || temp > CData.max_st
        lerr = 0;
    else
        dist(indx, 2) = temp;
        lerr = 1;
    end
end
end