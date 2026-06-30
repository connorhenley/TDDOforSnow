% estimateParamsXPwithNestedGridSearch.m
% Connor Henley
% 4/14/2023
%
% Main script that reads measurement data and fits parametric photon
% diffusion model to measurements.  Grid search algorithm is described in
% Sec. 2.3 of text.

%% Physical constants
tic;

c = 299792458; % Speed of light (m/s)
rho_ice = 916.5; % kg / m3 at T = -1 C, P = 1 atm
rho_air = 1.379; % kg / m3 at T = -1 C, P = 1 atm
n_ice_640 = 1.3083;  % Real component of refr. index of ice, 640 nm.
lambda_640 = 640e-9; % Wavelength
n_ice_905 = 1.3031;  % Real component of refr. index of ice, 905 nm.
lambda_905 = 905e-9; % Wavelength

%% Load data

datafile640 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_012423\data640_012423.txt';
datafile905 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_012423\data905_012423.txt';

% Import 640 nm data
data640 = readmatrix(datafile640, 'NumHeaderLines', 10);
ch_t0_640 = 1; % Channel that contains data 
% where laser directly illuminates detector FOV region, and snow surface 
% in this region is usually covered with opaque surface (e.g. wooden 
% ruler).  use this to find "bin zero" of remaining channels.
[~, ix_t0_640] = max(data640(:, ch_t0_640));  % Set "zero" time to peak time bin of direct return.
if size(data640, 1) > 25000
    data640((25001):end, :) = [];
end

% Import 905 nm data
ch_t0_905 = 1;
data905 = readmatrix(datafile905, 'NumHeaderLines', 10); % Direct return channel.
[~, ix_t0_905] = max(data905(:, ch_t0_905)); % Set "zero" time to peak time bin of direct return.

%% Process 640 nm data

bin_size_640 = 16e-12; % Time bin size (sec)
num_bins_640 = round(75e-9/bin_size_640); 
ix_ss_640 = [6 3 4 5];  % Spatial index of histogram to be fit
ss_640 = [0.04 0.06 0.08 0.10]; % Source-detector separation for each histogram (m)
fit_start_times_640 = 1e-9*[0.5 1.6 2.6 4.7]; % fit start time (sec)
% Current rule of thumb is to start fit at apparent position of the 
% diffusion signal peak (excluding interference).  Exceptions can be made 
% when peak is distorted by interference.

% Start and stop bins for noise gate (used to estimate constant background)
noise_start_640 = 20000; 
noise_stop_640 = 25000; 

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

    ix_ss = ix_ss_640(ii); % source-detector sep. index
    ss = ss_640(ii); % source-detector seperation

    yy_640 = data640(ix_t0_640:(ix_t0_640+num_bins_640-1), ix_ss)'; % Histogram data
    bg_640 = mean(data640(noise_start_640:noise_stop_640, ix_ss)); % Background level in histogram
    tt_640 = bin_size_640*(0:(length(yy_640)-1)); % Time bin values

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

    toc;

end

%% Process 905 nm data

bin_size_905 = 16e-12; % Time bin size (sec)
num_bins_905 = round(25e-9/bin_size_905);
ix_ss_905 = [2 3 4 5]; % Spatial index of histogram to be fit
ss_905 = [.04 .05 .06 .07]; % Source-detector separation for each histogram (m)
fit_start_times_905 = 1e-9*[0.6 0.9 1.3 2.1]; % fit start time (sec)
% Current rule of thumb is to start fit at apparent position of the 
% diffusion signal peak (excluding interference).  Exceptions can be made 
% when peak is distorted by interference.

% Start and stop bins for noise gate (used to estimate constant background)
noise_start_905 = 20000;
noise_stop_905 = 25000;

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

    ix_ss = ix_ss_905(ii); % source-detector sep. index
    ss = ss_905(ii); % source-detector seperation

    yy_905 = data905(ix_t0_905:(ix_t0_905+num_bins_905-1), ix_ss)'; % Histogram data
    bg_905 = mean(data905(noise_start_905:noise_stop_905, ix_ss)); % Background level in histogram
    tt_905 = bin_size_905*(0:(length(yy_905)-1)); % Time bin values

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
        [alpha_905, beta_905, gamma_905, delta_905, ~] ...
            = lossTableFn(yy_905, tt_905, ss, bg_905, ...
                [beta_min beta_max], [gamma_min gamma_max], [delta_min delta_max], ...
                recursive_LUT_size, fit_start, bin_size_905, n_ice_905, true);

        llebcfbc905s(:, :, jj+1, ii) = llebcf;

        disp(['alpha = ' num2str(alpha_905)])
        disp(['beta = ' num2str(beta_905)])
        disp(['gamma = ' num2str(gamma_905)])
        disp(['delta = ' num2str(delta_905)])

        toc;
    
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