% Replace with files I would like to visulize
resultsfile = "ni_flat_top_MAP_results_004.mat";
constfile = "ni_flat_top_constants.mat";
statsfile = "ni_data_stats.mat";
phasefile = "ni_lockin_ref_data.mat";

plot_phase(resultsfile, constfile, statsfile, phasefile)

%%

referencefile = "ni_simulation_properties.mat";
plot_mode_and_samples(resultsfile, constfile, referencefile)


%%

plot_correlations(resultsfile, referencefile)