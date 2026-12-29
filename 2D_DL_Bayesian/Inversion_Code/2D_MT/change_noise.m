function [lerr, sigma, dataset_number] = change_noise(sigma, CData)
if CData.number_of_datasets > 1
    dataset_number = randi(CData.number_of_datasets, 1);
    if dataset_number == 0
        dataset_number = 1;
    end
else
    dataset_number = 1;
end
temp = sigma(dataset_number) + randn * CData.sigma_noise;
% disp([sigma(dataset_number) temp])
% check for the bounds
if temp < CData.sigma_noise_min || temp > CData.sigma_noise_max
    lerr = 0;
else
    sigma(dataset_number) = temp;
    lerr = 1;
end
end