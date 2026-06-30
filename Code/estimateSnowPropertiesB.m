% estimateSnowPropertiesB.m
% Connor Henley
% 2/21/2024
%
% Script that estimates snow properties (ice volume fraction, grain size, 
% and black carbon concentration) from fitted photon diffusion model
% parameters.  Snow properties computed using equations provided in Sec.
% 2.3.3 of text.

clear all

%% Physical constants

c = 299792458; % Speed of light (m/s)
rho_ice = 916.5; % kg / m3 at T = -1 C, P = 1 atm
rho_air = 1.379; % kg / m3 at T = -1 C, P = 1 atm
n_ice_640 = 1.3083;  % Real component of refr. index of ice, 640 nm.
k_ice_640 = 1.2200e-8; % Imag. component of refr. index of ice, 640 nm.
lambda_640 = 640e-9; % Wavelength (m)
n_ice_905 = 1.3031;  % Real component of refr. index of ice, 905 nm.
k_ice_905 = 4.3200e-7; % Imag. component of refr. index of ice, 905 nm.
lambda_905 = 905e-9; % Wavelength (m)

folder = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_021623\' % Folder containing curve fit results
datafile = 'SRange_300x300nested.mat'; % Filename of MATLAB workspace containing curve fit results 
%datafile = 'SRange_300x300nested_redone_usethisone.mat'; % For 01/17 collect 
load([folder datafile], 'betas_640', 'betas_905', 'gammas_640', 'gammas_905', ...
               'vars_beta_640', 'vars_beta_905', 'vars_gamma_640', 'vars_gamma_905', ...
               'ss_640', 'ix_ss_640', 'ss_905', 'ix_ss_905')
outfile = 'Bmodel_results_rev.mat'; % Filename of output workspace containing estimated snow properties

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
cmax_v = max(vs(:)+sqrt(var_vs(:)));
cmin_v = min(vs(:)-sqrt(var_vs(:)));
clim([cmin_v cmax_v])
set(gca, 'FontSize', 14)
% Manually edit ticks so only 4 per axis

figure; imagesc(100*ss_905, 100*ss_640, 1e9*Cbcs);cd
title('C_{bc} (ppbw)')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar
cmax_Cbc = max(1e9*Cbcs(:)+1e9*sqrt(var_Cbcs(:)));
cmin_Cbc = min(1e9*Cbcs(:)-1e9*sqrt(var_Cbcs(:)));
clim([cmin_Cbc cmax_Cbc])
set(gca, 'FontSize', 14)
% Manually edit ticks so only 4 per axis

figure; imagesc(100*ss_905, 100*ss_640, 1e6*rs);
title('r_* (\mum)')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar
cmax_r = max(1e6*rs(:)+1e6*sqrt(var_rs(:)));
cmin_r = min(1e6*rs(:)-1e6*sqrt(var_rs(:)));
clim([cmin_r cmax_r])
set(gca, 'FontSize', 14)
% Manually edit ticks so only 4 per axis

% 905-only estimates
vs_905 = zeros(size(ix_ss_905));
rs_905 = zeros(size(ix_ss_905));

% Estimate ice volume fraction and grain size using only 905 nm curve fit
% parameters, assuming that absorption due to impurities is negligible at
% 905 nm.
for ii = 1:length(ix_ss_905)

    [vs_905(ii), rs_905(ii)] = ...
        computeVolFracAndRadiusB(betas_905(ii), gammas_905(ii), ...
        lambda_905, n_ice_905, k_ice_905); 
        disp(['(905-only) Estimated volume fraction is ' num2str(vs_905(ii)) ' .'])
        disp(['(905-only) Estimated grain radius is ' num2str(1e6*rs(ii,jj)) ' um.'])
        
end

save([folder outfile])