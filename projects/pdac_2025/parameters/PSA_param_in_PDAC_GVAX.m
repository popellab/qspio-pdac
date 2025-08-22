	% Function to generate object with model parameters to include in parameter
% sensitivity analysis
%
% Output: params -- object containing parameters
%                   -> for each parameter:
%                       - Adds the name of the parameter to the list
%                       - defines upper and lower bounds for uniform and
%                       loguniform
%                       - defines Median and Sigma for normal and lognormal
%                       - specifies the Sampling technique choose from:
%                           - uniform
%                           - loguniform
%                           - normal
%                           - lognormal
%         Examples:
%             % k1
%             params.names = [params.names; 'k1'];
%             params.k1.UpperBound = 1;
%             params.k1.LowerBound = 0;
%             params.k1.Sampling   = 'uniform';
%             params.k1.ScreenName = 'k1 binding rate';
%
%             % k2
%             params.names = [params.names; 'k2'];
%             params.k2.UpperBound = 1;
%             params.k2.LowerBound = 0;
%             params.k2.Sampling   = 'loguniform';
%             params.k2.ScreenName = 'k2 binding rate';
%
%             % k3
%             params.names = [params.names; 'k3'];
%             params.k3.Median     = 1;
%             params.k3.Sigma      = 1;
%             params.k3.Sampling   = 'normal';
%             params.k3.ScreenName = 'k3 binding rate';
%
%             % k4
%             params.names = [params.names; 'k4'];
%             params.k4.Median     = 1;
%             params.k4.Sigma      = 1;
%             params.k4.Sampling   = 'lognormal';
%             params.k4.ScreenName = 'k4 binding rate';

function params = PSA_param_in_PDAC_GVAX

params.names = {};

% n_CD8_clones
params.names = [params.names; 'n_CD8_clones'];
params.n_CD8_clones.Median     = log(35);
params.n_CD8_clones.Sigma      = 0.35;          % 2 × Median
params.n_CD8_clones.Sampling   = 'lognormal';
params.n_CD8_clones.ScreenName = 'Tumor-specific T-cell clone number (TMB)';

% n_Treg_clones
params.names = [params.names; 'n_Treg_clones'];
params.n_Treg_clones.Median     = log(63);
params.n_Treg_clones.Sigma      = 0.35;         % 2 × Median
params.n_Treg_clones.Sampling   = 'lognormal';
params.n_Treg_clones.ScreenName = 'Self-antigen-specific T-cell clone number';

% k_nCD8_act
params.names = [params.names; 'k_CD8_act'];
params.k_CD8_act.Median     = log(23);
params.k_CD8_act.Sigma      = 0.56;            % 2 × Median
params.k_CD8_act.Sampling   = 'lognormal';
params.k_CD8_act.ScreenName = 'Max rate of CD8+ T-cell activation by mAPCs';

% k_nTreg_act
params.names = [params.names; 'k_Treg_act'];
params.k_Treg_act.Median     = log(5);
params.k_Treg_act.Sigma      = 0.56;            % 2 × Median
params.k_Treg_act.Sampling   = 'lognormal';
params.k_Treg_act.ScreenName = 'Max rate of CD4+ Treg activation by APCs';

% k_CD8_pro
params.names = [params.names; 'k_CD8_pro'];
params.k_CD8_pro.Median     = log(1.0);
params.k_CD8_pro.Sigma      = 0.35;            % 2 × Median
params.k_CD8_pro.Sampling   = 'lognormal';
params.k_CD8_pro.ScreenName = 'Rate of CD8+ T-cell proliferation';

% k_Treg_pro
params.names = [params.names; 'k_Treg_pro'];
params.k_Treg_pro.Median     = log(1.0);
params.k_Treg_pro.Sigma      = 0.35;            % 2 × Median
params.k_Treg_pro.Sampling   = 'lognormal';
params.k_Treg_pro.ScreenName = 'Rate of CD4+ T-cell proliferation';

% k_CD8_death
params.names = [params.names; 'k_CD8_death'];
params.k_CD8_death.Median     = log(0.01);
params.k_CD8_death.Sigma      = 0.14;         % 2 × Median
params.k_CD8_death.Sampling   = 'lognormal';
params.k_CD8_death.ScreenName = 'Rate of CD8+ T-cell decay';

% k_Treg_death
params.names = [params.names; 'k_Treg_death'];
params.k_Treg_death.Median     = log(0.01);
params.k_Treg_death.Sigma      = 0.14;         % 2 × Median
params.k_Treg_death.Sampling   = 'lognormal';
params.k_Treg_death.ScreenName = 'Rate of CD4+ T-cell decay';

  % Add parameters using empirical priors from to-review
  params.names = [params.names; 'gamma_T_aCTLA4'];
  params.gamma_T_aCTLA4.Sampling = 'prior';
  params.gamma_T_aCTLA4.cancer_type = 'PDAC';
  params.gamma_T_aCTLA4.prior_source = 'to-review';  % Required field
  params.gamma_T_aCTLA4.ScreenName = 'Tumor antibody accessibility (empirical prior)';
end
