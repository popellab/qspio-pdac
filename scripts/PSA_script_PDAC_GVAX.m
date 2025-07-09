%% In silico Virtual Clinical Trial (Parameter Sensitivity Analysis PSA)
% Script for setting up and running in silico clinical trial
clear
close all
sbioreset

%% Create the model
immune_oncology_model_PDAC

%% Define dosing

dose_schedule = schedule_dosing({'nivolumab'}, 'nivolumab_dose', 3, 'nivolumab_schedule',[0,14,30]); 

%% Define and Prepare the Input and Output Parameters
% Generate New Parameter Sets (New Virtual Patient Cohort)
n_PSA = 100;

% Set distributions of the selected parameters for random sampling
params_in  = PSA_param_in_PDAC_GVAX;
% Set boundaries for model species - filter out those that are not within
% bounds. Filtering should not be mixed with the out params
% (only include those added in the present model)
params_out = PSA_param_out(model);
% Add selected model outputs to sensitivity analysis. See PSA_preObs (and functions within) for different possible outputs.
% I really don't get this part very well. What is going on here? Mostly for
% biomarker detection. Seeing if there are any pre-treatment outputs that
% correlate with post-treatment outputs. We don't need that here, I don't think.
% This should probably also be a separate function.
% params_in  = PSA_param_obs(params_in);
% Randomly generate parameter sets using Latin-Hypercube Sampling
params_in  = PSA_setup(model,params_in,n_PSA);

% Save Virtual Patient Cohort
% save('VP.mat', 'params_in', 'params_out')

%% Run Batch Simulations
warning('off','all')
% dbstop if warning
% dbclear all

sbioaccelerate(model, dose_schedule)
tic
[simDataPSA, params_out] = simbio_PSA(model,params_in,params_out,dose_schedule);
toc

%%
% diagnostic_plot(simDataPSA(1).simData,model);


%% Postprocess
% Postprocess Data -> Calculate Clonality, Percentages and ...
simDataPSApost = PSA_post(simDataPSA,params_out);

% Add pre-treatment observables to the params_in
% params_in = PSA_preObs(simDataPSA,simDataPSApost,params_in,params_out);

% Prepare the data for the rest of the analysis
params_out = PSA_prep(simDataPSA,simDataPSApost,params_out);

% Save and print data of interest (by assigning a unique code name for the trial)
% sprint_data(simDataPSA, simDataPSApost, params_in, params_out, 'TMB')

%% Perform and plot different types of analysis
PSA_PRCC(params_in,params_out,'plausible')

%% Plot params vs outputs
ix1 = find(params_in.names == "k_T0_death");
ix2 = find(params_out.names == "Teff_ratio_to_init");
scatter(params_in.all(:,ix1),params_out.post(:,ix2));
corr(params_in.all(:,ix1),params_out.post(:,ix2),"Type","Spearman")
[rho,pval]=partialcorr(params_in.all(:,ix1),params_out.post(:,ix2),params_in.all(:,[1:ix1-1 , ix1+1:end]),"Type","Spearman")
% partialcorr(params_out.post,params_in.all,"Type","Spearman")
