function [noise_proposed] = estimate_noise(CData, sigma)
% initialise the array
noise_proposed = CData.MT.err;
for idataset = 1:length(sigma)    
    indx = find(CData.MT.errindx == idataset);
    % update the value of uncertainity proposed
    noise_proposed(indx) = sigma(idataset) * CData.MT.err(indx);
end
end