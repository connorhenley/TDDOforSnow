% estimateParamsMCwithNestedGridSearchRevised.m
% Connor Henley
% 2/24/2024
%
% Script that reads measurement data and fits parametric photon
% diffusion model to simulated measurements generated with a monte-carlo 
% photon transport simulation.  Grid search algorithm is described in
% Sec. 2.3 of text. Primary difference with respect to the XP driver script
% concerns structure of input data--the fitting algorithm is the same.
%
% After curve fit parameters are obtained, snow properties (ice volume 
% fraction, grain size, and black carbon mixing ratio) are computed for all
% combinations of 640 / 905 nm curve fits.

c = 299792458; % Speed of light (m/s)
rho_ice = 916.5; % kg / m3 at T = -1 C, P = 1 atm
rho_air = 1.379; % kg / m3 at T = -1 C, P = 1 atm
n_ice_640 = 1.3083;  % Real component of refr. index of ice, 640 nm.
k_ice_640 = 1.2200e-8; % Imag. component of refr. index of ice, 640 nm.
lambda_640 = 640e-9; % Wavelength
n_ice_905 = 1.3031;  % Real component of refr. index of ice, 905 nm.
k_ice_905 = 4.3200e-7; % Imag. component of refr. index of ice, 905 nm.
lambda_905 = 905e-9; % Wavelength

%% Load 640 nm data
data_folder = 'C:\Users\dolor\SnowLiDARMonteCarlo\mcForSanityPlotsRevised\';
suffix = 'run_0'; %'run_1'; %'run_0';
load([data_folder 'sim_w_BG_' suffix '.mat'])

bin_size_640 = 16e-12; % Time bin size (sec)
num_bins_640 = round(75e-9/bin_size_640); 
fit_start_times_640 = 4.392e-9; %5.336e-9; %6.616e-9;  % fit start time (sec)
% Current rule of thumb is to start fit at apparent position of the 
% diffusion signal peak (excluding interference).  Exceptions can be made 
% when peak is distorted by interference.
ix_ss_640 = 8; %10; %10; % Spatial index of histogram to be fit

% Parameter search ranges
range_beta_640 = [5e6 4e9];
range_gamma_640 = [4.4e3 3e7];
range_delta_640 = [(3*range_gamma_640(1)/(2*c))^2 ...
                    (3*range_gamma_640(2)*n_ice_640/(2*c))^2];
LUT_size_640 = [50 50 50]; % Lookup table size for first, coarse grid search
num_recursions_640 = 4; % Number of times grid search is repeated with progressively smaller search range
num_recursive_delta_640 = 25; % Smaller search range for delta after first recursion
recursive_LUT_size = [LUT_size_640(1) LUT_size_640(2) num_recursive_delta_640]; % Lookup table for subsequent grid searches
llebcfbc640s = zeros(LUT_size_640(1), LUT_size_640(2), num_recursions_640, length(ix_ss_640)); % Initialize log-likelihood table

alphas_640 = zeros(size(ix_ss_640));
betas_640 = zeros(size(ix_ss_640));
gammas_640 = zeros(size(ix_ss_640));
deltas_640 = zeros(size(ix_ss_640));

L_640 = zeros(1, length(ix_ss_640));
grad_L_640 = zeros(4, length(ix_ss_640));
H_L_640 = zeros(4, 4, length(ix_ss_640));
Sigma_L_640 = zeros(4, 4, length(ix_ss_640));

vars_alpha_640 = zeros(size(ix_ss_640));
vars_beta_640 = zeros(size(ix_ss_640));
vars_gamma_640 = zeros(size(ix_ss_640));
vars_delta_640 = zeros(size(ix_ss_640));

% Estimate fit parameters for each source-detector seperation
for ii = 1:length(ix_ss_640)

    yy_640 = yy_mc(ix_ss_640, 1:num_bins_640); % Histogram data
    bg_640 = rrbb_mc(ix_ss_640); % Background level in histogram
    tt_640 = tt_mc(1:num_bins_640); % Time bin values
    ss_640 = ss_mc(ix_ss_640);

    ix_ss = ix_ss_640(ii); % source-detector sep. index
    ss = ss_640(ii); % source-detector seperation

    fit_start = fit_start_times_640(ii); % Fit start time

    disp(['Wavelength = 640 nm, s = ' num2str(100*ss) ' cm, tmin = ' num2str(1e9*fit_start)])

    % Coarse parameter fit via grid search
    [alpha_640, beta_640, gamma_640, delta_640, llebcf] = ...
        lossTableFn(yy_640, tt_640, ss, bg_640, ...
            range_beta_640, range_gamma_640, range_delta_640, LUT_size_640, ...
            fit_start, bin_size_640, n_ice_640, true);

    llebcfbc640s(:, :, 1, ii) = llebcf; % Record log-likelihood loss values

    disp(['alpha = ' num2str(alpha_640)])
    disp(['beta = ' num2str(beta_640)])
    disp(['gamma = ' num2str(gamma_640)])
    disp(['delta = ' num2str(delta_640)])

    beta_min = range_beta_640(1);
    beta_max = range_beta_640(2);
    gamma_min = range_gamma_640(1);
    gamma_max = range_gamma_640(2);
    
    % Recursively refine parameter estimates with grid searches across
    % progressively smaller parameter search ranges
    for jj = 1:(num_recursions_640-1)

        disp(['Recursion ' num2str(jj)])
    
        % Define new beta parameter search range
        cell_beta = (log10(beta_max) - log10(beta_min) )/(LUT_size_640(1) - 1);
        beta_min = 10^(log10(beta_640)-2*cell_beta);
        beta_max = 10^(log10(beta_640)+2*cell_beta);
        
        % Define new gamma parameter search range
        cell_gamma = (log10(gamma_max) - log10(gamma_min) )/(LUT_size_640(2) - 1);
        gamma_min = 10^(log10(gamma_640)-2*cell_gamma);
        gamma_max = 10^(log10(gamma_640)+2*cell_gamma);

        % New delta parameter search range defined as the range of
        % physically plausible delta values permitted by new gamma search
        % range        
        delta_min = (3*gamma_min/(2*c))^2;
        delta_max = (3*gamma_max*n_ice_640/(2*c))^2;
        
        % new estimate of fit parameters by grid search
        [alpha_640, beta_640, gamma_640, delta_640, llebcf] ...
            = lossTableFn(yy_640, tt_640, ss, bg_640, ...
                [beta_min beta_max], [gamma_min gamma_max], [delta_min delta_max], ...
                recursive_LUT_size, fit_start, bin_size_640, n_ice_640, true);

        llebcfbc640s(:, :, jj+1, ii) = llebcf;

        disp(['alpha = ' num2str(alpha_640)])
        disp(['beta = ' num2str(beta_640)])
        disp(['gamma = ' num2str(gamma_640)])
        disp(['delta = ' num2str(delta_640)])
    
    end

    % Record fit parameters for histogram ii
    alphas_640(ii) = alpha_640;
    betas_640(ii) = beta_640;
    gammas_640(ii) = gamma_640;
    deltas_640(ii) = delta_640;
    
    bmin = round(fit_start/bin_size_640);
    bmax = length(tt_640);
    
    % Copmute fit loss, loss gradients, and loss Hessian
    [L_640(ii), grad_L_640(:, ii), H_L_640(:, :, ii)] = ...
        lossDerivatives([alpha_640; beta_640; gamma_640; delta_640], ...
            ss, tt_640, yy_640, bg_640, true, bmin, bmax);

    % Use Hessian of loss function to estimate uncertainty in parameter estimates
    Sigma_L = inv(squeeze(H_L_640(:, :, ii)));
    Sigma_L_640(:, :, ii) = Sigma_L;
    vars_alpha_640(ii) = Sigma_L_640(1, 1, ii);
    vars_beta_640(ii) = Sigma_L_640(2, 2, ii);
    vars_gamma_640(ii) = Sigma_L_640(3, 3, ii);
    vars_delta_640(ii) = Sigma_L_640(4, 4, ii);

end

%% Load 905 nm data
data_folder = 'C:\Users\dolor\SnowLiDARMonteCarlo\mcForSanityPlotsRevised\';
suffix = 'run_2'; %'run_3'; %'run_2';
load([data_folder 'sim_w_BG_' suffix '.mat'])

bin_size_905 = 16e-12; % Time bin size (sec)
num_bins_905 = round(25e-9/bin_size_905);
fit_start_times_905 = 1.448e-9; %2.056e-9; %2.056e-9; % fit start time (sec)
% Current rule of thumb is to start fit at apparent position of the 
% diffusion signal peak (excluding interference).  Exceptions can be made 
% when peak is distorted by interference.
ix_ss_905 = 5; %7; %7; % Spatial index of histogram to be fit

% Parameter search ranges
range_beta_905 = [2e7 4e9];
range_gamma_905 = [4.4e3 3.3E7];
range_delta_905 = [(3*range_gamma_905(1)/(2*c))^2 ...
                    (3*range_gamma_905(2)*n_ice_905/(2*c))^2];
LUT_size_905 = [50 50 50]; % Lookup table size for first, coarse grid search
num_recursions_905 = 4; % Number of times grid search is repeated with progressively smaller search range
num_recursive_delta_905 = 25; % Smaller search range for delta after first recursion
recursive_LUT_size = [LUT_size_905(1) LUT_size_905(2) num_recursive_delta_905]; % Lookup table for subsequent grid searches
llebcfbc905s = zeros(LUT_size_905(1), LUT_size_905(2), num_recursions_905, length(ix_ss_905)); % Initialize log-likelihood table

alphas_905 = zeros(size(ix_ss_905));
betas_905 = zeros(size(ix_ss_905));
gammas_905 = zeros(size(ix_ss_905));
deltas_905 = zeros(size(ix_ss_905));

L_905 = zeros(1, length(ix_ss_905));
grad_L_905 = zeros(4, length(ix_ss_905));
H_L_905 = zeros(4, 4, length(ix_ss_905));
Sigma_L_905 = zeros(4, 4, length(ix_ss_905));

vars_alpha_905 = zeros(size(ix_ss_905));
vars_beta_905 = zeros(size(ix_ss_905));
vars_gamma_905 = zeros(size(ix_ss_905));
vars_delta_905 = zeros(size(ix_ss_905));

% Estimate fit parameters for each source-detector seperation
for ii = 1:length(ix_ss_905)

    yy_905 = yy_mc(ix_ss_905, 1:num_bins_905); % Histogram data
    bg_905 = rrbb_mc(ix_ss_905); % Background level in histogram
    tt_905 = tt_mc(1:num_bins_905); % Time bin values
    ss_905 = ss_mc(ix_ss_905);

    ix_ss = ix_ss_905(ii); % source-detector sep. index
    ss = ss_905(ii); % source-detector seperation

    fit_start = fit_start_times_905(ii); % Fit start time

    disp(['Wavelength = 905 nm, s = ' num2str(100*ss) ' cm, tmin = ' num2str(1e9*fit_start)])

    % Coarse parameter fit via grid search
    [alpha_905, beta_905, gamma_905, delta_905, llebcf] = ...
        lossTableFn(yy_905, tt_905, ss, bg_905, ...
            range_beta_905, range_gamma_905, range_delta_905, LUT_size_905, ...
            fit_start, bin_size_905, n_ice_905, true);

    llebcfbc905s(:, :, 1, ii) = llebcf; % Record log-likelihood loss values

    disp(['alpha = ' num2str(alpha_905)])
    disp(['beta = ' num2str(beta_905)])
    disp(['gamma = ' num2str(gamma_905)])
    disp(['delta = ' num2str(delta_905)])

    beta_min = range_beta_905(1);
    beta_max = range_beta_905(2);
    gamma_min = range_gamma_905(1);
    gamma_max = range_gamma_905(2);
    
    % Recursively refine parameter estimates with grid searches across
    % progressively smaller parameter search ranges
    for jj = 1:(num_recursions_905-1)

        disp(['Recursion ' num2str(jj)])
    
        % Define new beta parameter search range
        cell_beta = (log10(beta_max) - log10(beta_min) )/(LUT_size_905(1) - 1);
        beta_min = 10^(log10(beta_905)-2*cell_beta);
        beta_max = 10^(log10(beta_905)+2*cell_beta);
        
        % Define new gamma parameter search range
        cell_gamma = (log10(gamma_max) - log10(gamma_min) )/(LUT_size_905(2) - 1);
        gamma_min = 10^(log10(gamma_905)-2*cell_gamma);
        gamma_max = 10^(log10(gamma_905)+2*cell_gamma);
        
        % New delta parameter search range defined as the range of
        % physically plausible delta values permitted by new gamma search
        % range
        delta_min = (3*gamma_min/(2*c))^2;
        delta_max = (3*gamma_max*n_ice_640/(2*c))^2;
        
        % new estimate of fit parameters by grid search
        [alpha_905, beta_905, gamma_905, delta_905, llebcf] ...
            = lossTableFn(yy_905, tt_905, ss, bg_905, ...
                [beta_min beta_max], [gamma_min gamma_max], [delta_min delta_max], ...
                recursive_LUT_size, fit_start, bin_size_905, n_ice_905, true);

        llebcfbc905s(:, :, jj+1, ii) = llebcf;

        disp(['alpha = ' num2str(alpha_905)])
        disp(['beta = ' num2str(beta_905)])
        disp(['gamma = ' num2str(gamma_905)])
        disp(['delta = ' num2str(delta_905)])
    
    end

    % Record fit parameters for histogram ii
    alphas_905(ii) = alpha_905;
    betas_905(ii) = beta_905;
    gammas_905(ii) = gamma_905;
    deltas_905(ii) = delta_905;
    
    bmin = round(fit_start/bin_size_905);
    bmax = length(tt_905);
    
    % Copmute fit loss, loss gradients, and loss Hessian
    [L_905(ii), grad_L_905(:, ii), H_L_905(:, :, ii)] = ...
        lossDerivatives([alpha_905; beta_905; gamma_905; delta_905], ...
            ss, tt_905, yy_905, bg_905, true, bmin, bmax);

    % Use Hessian of loss function to estimate uncertainty in parameter estimates
    Sigma_L = inv(squeeze(H_L_905(:, :, ii)));
    Sigma_L_905(:, :, ii) = Sigma_L;
    vars_alpha_905(ii) = Sigma_L_905(1, 1, ii);
    vars_beta_905(ii) = Sigma_L_905(2, 2, ii);
    vars_gamma_905(ii) = Sigma_L_905(3, 3, ii);
    vars_delta_905(ii) = Sigma_L_905(4, 4, ii);

end

%% Determine snow density, soot mixing ratio, and grain radius

vs = zeros(length(ix_ss_640), length(ix_ss_905));
Cbcs = zeros(length(ix_ss_640), length(ix_ss_905));
rhos = zeros(length(ix_ss_640), length(ix_ss_905));
rs = zeros(length(ix_ss_640), length(ix_ss_905));

var_vs = zeros(length(ix_ss_640), length(ix_ss_905));
var_Cbcs = zeros(length(ix_ss_640), length(ix_ss_905));
var_rhos = zeros(length(ix_ss_640), length(ix_ss_905));
var_rs = zeros(length(ix_ss_640), length(ix_ss_905));

% Estimate snow properties for every possible combination of 640nm and
% 905nm source-detector seperations.
for ii = 1:length(ix_ss_640)
    for jj = 1:length(ix_ss_905)

        disp(['s640 = ' num2str(ss_640(ii)) ' cm, s905 = ' num2str(ss_905(jj)) ' cm.'])

        % Compute ice volume fraction and blak carbon concentration from
        % fitted beta (exponential decay) parameters, as well as
        % uncertainties
        [vs(ii, jj), Cbcs(ii, jj), var_vs(ii, jj), var_Cbcs(ii, jj)] = ...
            computeVolFracAndCbcB(betas_640(ii), betas_905(jj), ...
                lambda_640, n_ice_640, k_ice_640, vars_beta_640(ii), ...
                lambda_905, n_ice_905, k_ice_905, vars_beta_905(jj));

        % Compute snow mass density from ice volume fraction 
        rhos(ii, jj) = rho_air + vs(ii, jj)*(rho_ice - rho_air);
        var_rhos(ii, jj) = var_vs(ii, jj)*(rho_ice - rho_air)^2;

        disp(['Estimated volume fraction is ' num2str(vs(ii, jj)) ' +/- ' num2str(sqrt(var_vs(ii, jj))) '.'])
        disp(['Estimated snow density is ' num2str(rhos(ii, jj)) ' +/- ' num2str(sqrt(var_rhos(ii, jj))) ' kg/m3.'])
        disp(['Estimated soot mixing ratio is ' num2str(1e9*Cbcs(ii, jj)) ' +/- ' num2str(1e9*sqrt(var_Cbcs(ii, jj))) ' ppbw.'])

        % Compute grain size from fitted gamma (rate of photon cloud's
        % spatial expansion) parameters as well as computed ice volume
        % fraction and black carbon concentration.
        [rs(ii, jj), var_rs(ii, jj)] = computeGrainRadiusB(...
            gammas_640(ii), gammas_905(jj), ...
            vars_gamma_640(ii), vars_gamma_905(jj), ...
            vs(ii,jj), Cbcs(ii,jj), var_vs(ii,jj), var_Cbcs(ii,jj), ...
            lambda_640, n_ice_640, k_ice_640, ...
            lambda_905, n_ice_905, k_ice_905);

        disp(['Estimated grain radius is ' num2str(1e6*rs(ii,jj)) ' +/- ' num2str(1e6*sqrt(var_rs(ii,jj))) ' um.'])

    end
end

% Plots

figure; imagesc(100*ss_905, 100*ss_640, vs);
title('v_*')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar
clim([0 0.6])

figure; imagesc(100*ss_905, 100*ss_640, 1e9*Cbcs);
title('C_{bc} (ppbw)')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar
clim([0 600])

figure; imagesc(100*ss_905, 100*ss_640, 1e6*rs);
title('r_*')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar
clim([0 600])



% 905-only estimates
vs_905 = zeros(size(ix_ss_905));
rs_905 = zeros(size(ix_ss_905));

% Estimate ice volume fraction and grain size using only 905 nm curve fit
% parameters, assuming that absorption due to impurities is negligible at
% 905 nm.
for ii = 1:length(ix_ss_905)

    [vs_905(ii), rs_905(ii)] = ...
        computeVolFracAndRadiusB( betas_905(ii), gammas_905(ii), ...
        lambda_905, n_ice_905, k_ice_905);

        disp(['(905-only) Estimated volume fraction is ' num2str(vs_905(ii)) ' .'])
        disp(['(905-only) Estimated grain radius is ' num2str(1e6*rs(ii,jj)) ' um.'])

end