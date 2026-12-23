function [] = plot_correlations(resultsfile, referencefile)
% Plot results from single temperature map estimation

% Read in .mat files
map = load(resultsfile);
ref_params = load(referencefile);


% Indices
T = ref_params.T;
num_T = length(T); % number of temperatures
film_kC_idx = 1:2*num_T;
sub_kC_idx = 2*num_T+2:4*num_T+1;


% Correlation Matrices
indx = false(size(map.hessian,1),1);
indx([film_kC_idx, sub_kC_idx]) = true;
Sp = inv(schur_comp(map.hessian,indx));
Sp = 0.5*(Sp+Sp.');
corr_kC = corrcov(Sp);

% 1 -- film thermal conductivity
% 2 -- film volumetric heat capacity
% 3 -- substrate thermal conductivity
% 4 -- substrate volumetric heat capacity
figure(1)
clf
colLabels = {'k_f','C_f','k_s','C_s'};
rowLabels = {'k_f','C_f','k_s','C_s'};
heatmap(colLabels, rowLabels, corr_kC)
clim([-1,1])
colorbar


% Diffusivity correlations
% compute S_lnD and correlations
A = [eye(num_T),-eye(num_T),zeros(num_T,num_T),zeros(num_T,num_T);
    zeros(num_T,num_T), zeros(num_T,num_T), eye(num_T), eye(num_T)];
S_lnD = A*Sp*A.';
corr_D = corrcov(S_lnD);

% Plot diffusivity correlations
% 1 -- film thermal diffusivity
% 2 -- substrate thermal diffusivity
figure(2);
clf
colLabels = {'D_f','D_s'};
rowLabels = {'D_f','D_s'};
heatmap(colLabels, rowLabels, corr_D)
clim([-1,1])
colorbar;
end