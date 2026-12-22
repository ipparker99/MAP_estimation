clear; clc;

% Prior parameters?
[mu_lnkf, sigma_lnkf] = mode_S_2_mu_sigma(15, 30, 0.95);
mu_lnks = mu_lnkf; 
sigma_lnks = sigma_lnkf;
[mu_lnCf, sigma_lnCf] = mode_S_2_mu_sigma(2.25, 2.5, 0.95);
mu_lnCs = mu_lnCf; 
sigma_lnCs = sigma_lnCf;
[mu_lnhf, sigma_lnhf] = mode_S_2_mu_sigma(0.145, 1.07, 0.95);
[mu_lnell, sigma_lnell] = mode_S_2_mu_sigma(300, 3, 0.95);
[mu_lnsigmaT, sigma_lnsigmaT] = mode_S_2_mu_sigma(deg2rad(1), 10, 0.95);
mu_lnkappaT = -2*mu_lnsigmaT; 
sigma_lnkappaT = 2*sigma_lnsigmaT;

% Constants
lnaf = log(72.4); % log optical absorption coefficient of film
lnas = log(13.2e-6); % log optical absorption coefficient of substrate
logitRf = -inf; % logit transformed optical reflectivity of the film
logitRs = -inf; % logit transformed optical reflectivity of the substrate
P = 1000; % Laser power (arbitrary units?)
sx = 100; % Laser radius in x-direction (um)
sy = 122; % Laser radius in y-direction (um)
lnRth = -inf; % Log film/substrate thermal contact resitance, 
% lnRth=-inf -> Rth = 0 

save("ni_flat_top_constants.mat", ...
    "mu_lnkf", "mu_lnks", "mu_lnCf", "mu_lnCs", "mu_lnhf", ...
    "mu_lnell", "mu_lnkappaT", ...
    "sigma_lnkf", "sigma_lnks", "sigma_lnCf", "sigma_lnCs", "sigma_lnhf", ...
    "sigma_lnell", "sigma_lnkappaT", ...
    "lnaf", "lnas", "logitRf", "logitRs", "P", "sx", "sy", "lnRth");

% function [mode, S] = mu_sigma_2_mode_S(mu, sigma, alpha)
%     mode = exp(mu-sigma.^2);
%     S = get_logN_HDI_param(sigma=sigma, alpha=alpha);
% end

function [mu, sigma] = mode_S_2_mu_sigma(mode, S, alpha)
    sigma = get_logN_HDI_param(S=S, alpha=alpha);
    mu = log(mode) + sigma.^2;
end