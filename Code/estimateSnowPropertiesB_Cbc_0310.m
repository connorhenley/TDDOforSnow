% estimateSnowPropertiesB_Cbc_0310.m
% Connor Henley
% 2/21/2024
%
% Script that estimates snow properties (ice volume fraction, grain size, 
% and black carbon concentration) from fitted photon diffusion model
% parameters.  Snow properties computed using equations provided in Sec.
% 2.3.3 of text.
%
% This script was used to process data from the second of two soot addition 
% experiments described in Section 4.2 of the text.

clear all

%% Physical constants

c = 299792458; % Speed of light (m/s)
rho_ice = 916.5; % kg / m3 at T = -1 C, P = 1 atm
rho_air = 1.379; % kg / m3 at T = -1 C, P = 1 atm
n_ice_640 = 1.3083;  % Real component of refr. index of ice, 640 nm.
k_ice_640 = 1.2200e-8; % Imag. component of refr. index of ice, 640 nm.
lambda_640 = 640e-9; % Wavelength
n_ice_905 = 1.3031;  % Real component of refr. index of ice, 905 nm.
k_ice_905 = 4.3200e-7; % Imag. component of refr. index of ice, 640 nm.
lambda_905 = 905e-9; % Wavelength

folder = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_031023\' % Folders 
% containing curve fit results Filenames of MATLAB workspaces containing 
% curve fit results for different concentrations of added soot
filenames = {'SRange_300x300_0ppbw_nested.mat'; ...
             'SRange_300x300_250ppbw_nested.mat'; ...
             'SRange_300x300_500ppbw_nested.mat'; ...
             'SRange_300x300_750ppbw_nested.mat'; ...
             'SRange_300x300_1000ppbw.mat'};
             
outfile = 'Bmodel_results_Cbc_0310_rev.mat'; % Filename of output workspace containing estimated snow properties
             
ixs_640 = [1 1 1 1 1];
ixs_905 = [2 2 2 1 1];

vs = zeros(size(ixs_640));
Cbcs = zeros(size(ixs_640));
rhos = zeros(size(ixs_640));
rs = zeros(size(ixs_640));

var_vs = zeros(size(ixs_640));
var_Cbcs = zeros(size(ixs_640));
var_rhos = zeros(size(ixs_640));
var_rs = zeros(size(ixs_640));

% Estimate snow properties for every possible combination of 640nm and
% 905nm source-detector seperations.
for kk = 1:length(ixs_640)

    load([folder filenames{kk}], 'betas_640', 'betas_905', 'gammas_640', 'gammas_905', ...
        'vars_beta_640', 'vars_beta_905', 'vars_gamma_640', 'vars_gamma_905', ...
        'ss_640', 'ix_ss_640', 'ss_905', 'ix_ss_905')

    % Compute ice volume fraction and blak carbon concentration from
    % fitted beta (exponential decay) parameters, as well as
    % uncertainties
    [vs(kk), Cbcs(kk), var_vs(kk), var_Cbcs(kk)] = ...
        computeVolFracAndCbcB(betas_640(ixs_640(kk)), betas_905(ixs_905(kk)), ...
        lambda_640, n_ice_640, k_ice_640, vars_beta_640(ixs_640(kk)), ...
        lambda_905, n_ice_905, k_ice_905, vars_beta_905(ixs_905(kk)));

    % Compute snow mass density from ice volume fraction
    rhos(kk) = rho_air + vs(kk)*(rho_ice - rho_air);
    var_rhos(kk) = var_vs(kk)*(rho_ice - rho_air)^2;

    disp(['Estimated volume fraction is ' num2str(vs(kk)) ' +/- ' num2str(sqrt(var_vs(kk))) '.'])
    disp(['Estimated snow density is ' num2str(rhos(kk)) ' +/- ' num2str(sqrt(var_rhos(kk))) ' kg/m3.'])
    disp(['Estimated soot mixing ratio is ' num2str(1e9*Cbcs(kk)) ' +/- ' num2str(1e9*sqrt(var_Cbcs(kk))) ' ppbw.'])

    % Compute grain size from fitted gamma (rate of photon cloud's
    % spatial expansion) parameters as well as computed ice volume
    % fraction and black carbon concentration.
    [rs(kk), var_rs(kk)] = computeGrainRadiusB(...
        gammas_640(ixs_640(kk)), gammas_905(ixs_905(kk)), ...
        vars_gamma_640(ixs_640(kk)), vars_gamma_905(ixs_905(kk)), ...
        vs(kk), Cbcs(kk), var_vs(kk), var_Cbcs(kk), ...
        lambda_640, n_ice_640, k_ice_640, ...
        lambda_905, n_ice_905, k_ice_905);

    disp(['Estimated grain radius is ' num2str(1e6*rs(kk)) ' +/- ' num2str(1e6*sqrt(var_rs(kk))) ' um.'])


end

% Plots

%figure; imagesc(100*ss_905, 100*ss_640, vs);
%title('v_*')
%xlabel('s_{905} (cm)')
%ylabel('s_{640} (cm)')
%colorbar
%clim([0 0.6])

%figure; imagesc(100*ss_905, 100*ss_640, 1e9*Cbcs);cd
%title('C_{bc} (ppbw)')
%xlabel('s_{905} (cm)')
%ylabel('s_{640} (cm)')
%colorbar
%clim([0 600])

%figure; imagesc(100*ss_905, 100*ss_640, 1e6*rs);
%title('r_*')
%xlabel('s_{905} (cm)')
%ylabel('s_{640} (cm)')
%colorbar
%clim([0 600])

% 905-only estimates
vs_905 = zeros(size(ix_ss_905));
rs_905 = zeros(size(ix_ss_905));

% Estimate ice volume fraction and grain size using only 905 nm curve fit
% parameters, assuming that absorption due to impurities is negligible at
% 905 nm.
for kk = 1:length(ixs_905)
  
  load([folder filenames{kk}], 'betas_640', 'betas_905', 'gammas_640', 'gammas_905', ...
               'vars_beta_640', 'vars_beta_905', 'vars_gamma_640', 'vars_gamma_905', ...
               'ss_640', 'ix_ss_640', 'ss_905', 'ix_ss_905')

    [vs_905(kk), rs_905(kk)] = ...
        computeVolFracAndRadiusB(betas_905(ixs_905(kk)), gammas_905(ixs_905(kk)), ...
        lambda_905, n_ice_905, k_ice_905); 
        disp(['(905-only) Estimated volume fraction is ' num2str(ixs_905(kk)) ' .'])
        disp(['(905-only) Estimated grain radius is ' num2str(1e6*rs(ixs_905(kk))) ' um.'])
        
end

save([folder outfile])