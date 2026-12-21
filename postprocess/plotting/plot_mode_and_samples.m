function [] = plot_mode_and_samples(resultsfile, constfile, referencefile)
% Plot results from single temperature map estimation

% Read in .mat files
map = load(resultsfile);
constants = load(constfile);
ref_params = load(referencefile);


% Indices
T = ref_params.T;
num_T = length(T); % number of temperatures
film_kC_idx = 1:2*num_T;
kf_idx = 1:num_T;
Cf_idx = num_T+1:2*num_T;
sub_kC_idx = 2*num_T+2:4*num_T+1;
ks_idx = 2*num_T+2:3*num_T+1;
Cs_idx = 3*num_T+2:4*num_T+1;
lnell_idx = 4*num_T+3: 4*num_T+6;

% Marginalize out film and substrate thicknesses 
indx = false(size(map.hessian,1),1);
indx([film_kC_idx, sub_kC_idx, lnell_idx]) = true; % indices to keep

% Obtain marginal hessian with Schur complement
H_marg = schur_comp(map.hessian, indx);

% Obtain the covariance
Sp = inv(H_marg); % invert hessian to obtain covariance
Sp = 0.5*(Sp+Sp.'); % symmetrize against round-off

% Mean of the distribution
mu = map.x(indx);

% Prior mean of the distribution
mu0 = @(T) [constants.mu_lnkf, constants.mu_lnCf, constants.mu_lnks,...
    constants.mu_lnCs] .* ones(length(T),1);

% Prior standard deviation of the distribution
sigma0 = {...
    @(T) constants.sigma_lnkf .* ones(length(T),1);...
    @(T) constants.sigma_lnCf .* ones(length(T),1);...
    @(T) constants.sigma_lnks .* ones(length(T),1);...
    @(T) constants.sigma_lnCs .* ones(length(T),1);...
};

% Sample points for posterior samples
Ts = T;
N_samp = 500;

% sample posterior
posterior_samples = sample_posterior_predictive(T, Ts, mu0, sigma0, mu, Sp, N_samp);
posterior_samples = reshape(posterior_samples, N_samp, [], 4);

% Indices for schur_comp call
indx = false(size(map.hessian,1),1);
indx(film_kC_idx) = true;

% Marginalize out everything except kf and Cf
Hp = schur_comp(map.hessian, indx); % compute marginal hessian
Sp = inv(Hp); % invert hessian to obtain covariance
Sp = 0.5*(Sp+Sp.'); % symmetrize round-off error

% Covariance of the diffusivity
Sp_Df = Sp(kf_idx,kf_idx) + Sp(Cf_idx,Cf_idx) - 2*Sp(kf_idx,Cf_idx);

lnDf = map.x(kf_idx) - map.x(Cf_idx);

% Get mode and covariance
[mode_Df, S] = get_mode_S(lnDf, sqrt(diag(Sp_Df)));


%% Film diffusivity inference plot
ref_Ds = ref_params.Ds * 1E+06;   % thermal diffusivity (mm^2/s)
ref_Df = ref_params.Df * 1E+06; % thermal diffusivity (mm^2/s)

lnDf_samples = posterior_samples(:,:,1)-posterior_samples(:,:,2);
Df_samples = exp(lnDf_samples);

% Plot samples
figure(1)
clf
histogram(Df_samples,DisplayName="Posterior samples");
hold on

% Reference value
xline(ref_Df,Color="r",LineWidth=2,DisplayName="Reference value")
xline(mode_Df, Color="black",LineWidth=2, DisplayName="Posterior Mode")

% Plot legend, add labels, fontsize
legend
xlabel("Film Diffusivity (mm^2/s)")
fontsize(18,"points")


% Indicies for substrate k and C
indx = false(size(map.hessian,1),1);
indx(sub_kC_idx) = true;

% Marginalize out everything except ks and Cs
Hp = schur_comp(map.hessian, indx);
Sp = inv(Hp);
Sp = 0.5*(Sp+Sp.');

% Covariance of the diffusivity
Sp = Sp(kf_idx,kf_idx) + Sp(Cf_idx, Cf_idx)...
    - 2*Sp(kf_idx,Cf_idx);

% Get mode and covariance
[mode_Ds,S] = get_mode_S(map.x(ks_idx)...
    -map.x(Cs_idx), sqrt(diag(Sp)));

Ts_values = ones(size(posterior_samples(:,:,3))) * Ts;
lnDs_samples = posterior_samples(:,:,3) - posterior_samples(:,:,4);
Ds_samples = exp(lnDs_samples);

figure(2); 
clf
histogram(Ds_samples, DisplayName="Posterior samples");
hold on

xline(ref_Ds,Color="r",LineWidth=2, DisplayName="Reference value")
xline(mode_Ds , Color="black", LineWidth=2, DisplayName="Posterior mode")

legend
xlabel("Diffusivity (mm^2/s)")
fontsize(18,"points")
end

function [mode, S] = get_mode_S(mu, sigma)
    mode = exp(mu - sigma.^2);
    S = zeros(size(sigma));
    for i = 1:length(sigma)
        S(i) = get_logN_HDI_param(sigma=sigma(i), alpha=0.95);
    end
end