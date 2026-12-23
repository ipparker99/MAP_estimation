% Setup prior log normal distribution and specify constant parameters.

clear; clc;
%% Prior log normal distributions
% Obtain log normal distributions such that the probability of X being on
% the interval [mode/S,mode*S] is alpha, i.e. that 
% alpha = P(mode/S < X < mode*S)

% Set probability level
alpha = 0.95;

% Film thermal conductivity log normal mean and standard deviation
mode_kf = 15; % Mode of film thermal conductivity (W/m/K)
S_kf = 30; % Multiplication factor for film thermal conductivity mode
[mu_lnkf, sigma_lnkf] = mode_S_2_mu_sigma(mode_kf, S_kf, alpha); % Get 
% mean of ln(kf) and standard deviation of ln(kf) 
% such that P(mode/S < kf < mode*S)

% Substrate thermal conductivity log normal mean and standard deviation 
mu_lnks = mu_lnkf; 
sigma_lnks = sigma_lnkf;

% Film volumetric heat capacity log normal mean and standard deviation
mode_Cf = 2.25; % J / cm^3 / K
S_Cf = 2.5; % multiplicative factor for interval
[mu_lnCf, sigma_lnCf] = mode_S_2_mu_sigma(mode_Cf, S_Cf, alpha);

% Substrate volumetric heat capacity log normal mean and standard deviation
mu_lnCs = mu_lnCf; 
sigma_lnCs = sigma_lnCf;

% Film thickness
mode_hf = 0.145; % Mode of film thickness (um)
S_hf = 1.07; % Multiplicative factor for interval
[mu_lnhf, sigma_lnhf] = mode_S_2_mu_sigma(0.145, 1.07, 0.95);

% Length scale priors
mode_ell = 300; % Length scale, units of temperature (K)
S_lnell = 3; % Multiplicative factor for interval
[mu_lnell, sigma_lnell] = mode_S_2_mu_sigma(300, 3, alpha);

% sigmaT, another modeling error term?
mode_sigmaT = deg2rad(1); % (deg)
S_sigmaT = 10; % Multiplicative factor for interval
[mu_lnsigmaT, sigma_lnsigmaT] = mode_S_2_mu_sigma(mode_sigmaT,...
    S_sigmaT, alpha);

% kappaT might be phase lag model-error concentration parameter
mu_lnkappaT = -2*mu_lnsigmaT;
sigma_lnkappaT = 2*sigma_lnsigmaT;

%% Constants
lnaf = log(1E+06); % log optical absorption coefficient of film
lnas = log(1E+06); % log optical absorption coefficient of substrate
logitRf = -inf; % logit transformed optical reflectivity of the film
logitRs = -inf; % logit transformed optical reflectivity of the substrate
P = 1000; % Laser power (arbitrary units?)
sx = 122; % Laser radius in x-direction (um)
sy = 100; % Laser radius in y-direction (um)
lnRth = -inf; % Log film/substrate thermal contact resitance, 
% lnRth=-inf -> Rth = 0 
lnhs = log(1500); % units log(um)
f = [15, 15] * 1E-06; % modulation frequency MHz
T = 300; % Ambient temperature (K)

% Solver settings
Nx = 256; % Nx^2 number of grid points

save("ni_flat_top_constants.mat", ...
    "mu_lnkf", "mu_lnks", "mu_lnCf", "mu_lnCs", "mu_lnhf", ...
    "mu_lnell", "mu_lnkappaT", ...
    "sigma_lnkf", "sigma_lnks", "sigma_lnCf", "sigma_lnCs", "sigma_lnhf", ...
    "sigma_lnell", "sigma_lnkappaT", ...
    "lnhs", "lnaf", "lnas", "logitRf", "logitRs", "P", "sx", "sy",...
    "lnRth", "f", "T", "Nx");

% function [mode, S] = mu_sigma_2_mode_S(mu, sigma, alpha)
%     mode = exp(mu-sigma.^2);
%     S = get_logN_HDI_param(sigma=sigma, alpha=alpha);
% end

function [mu, sigma] = mode_S_2_mu_sigma(mode, S, alpha)
% mode of X
% S is a multiplication factor
% alpha is a probability level, e.g 0.95 = alpha = P(mode/S < X < mode*S)
% mu is the mean of log(X)
% sigma is the standard deviation of log(X), such that 
% alpha = P(mode/S < X < mode*S) holds
    sigma = get_logN_HDI_param(S=S, alpha=alpha);
    mu = log(mode) + sigma.^2;
end