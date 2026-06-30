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

datafile = '/Users/connor/Documents/SnowCode/Experiments_012423/SRange_300x300nested.mat';
load(datafile, 'betas_640', 'betas_905', 'gammas_640', 'gammas_905', ...
               'vars_beta_640', 'vars_beta_905', 'vars_gamma_640', 'vars_gamma_905', ...
               'ss_640', 'ix_ss_640', 'ss_905', 'ix_ss_905')

vs = zeros(length(ix_ss_640), length(ix_ss_905));
Cbcs = zeros(length(ix_ss_640), length(ix_ss_905));
rhos = zeros(length(ix_ss_640), length(ix_ss_905));
rs = zeros(length(ix_ss_640), length(ix_ss_905));

var_vs = zeros(length(ix_ss_640), length(ix_ss_905));
var_Cbcs = zeros(length(ix_ss_640), length(ix_ss_905));
var_rhos = zeros(length(ix_ss_640), length(ix_ss_905));
var_rs = zeros(length(ix_ss_640), length(ix_ss_905));

for ii = 1:length(ix_ss_640)
    for jj = 1:length(ix_ss_905)

        disp(['s640 = ' num2str(ss_640(ii)) ' cm, s905 = ' num2str(ss_905(jj)) ' cm.'])

        [vs(ii, jj), Cbcs(ii, jj), var_vs(ii, jj), var_Cbcs(ii, jj)] = ...
            computeVolFracAndCbcB(betas_640(ii), betas_905(jj), ...
                lambda_640, n_ice_640, k_ice_640, vars_beta_640(ii), ...
                lambda_905, n_ice_905, k_ice_905, vars_beta_905(jj));

        rhos(ii, jj) = rho_air + vs(ii, jj)*(rho_ice - rho_air);
        var_rhos(ii, jj) = var_vs(ii, jj)*(rho_ice - rho_air)^2;

        disp(['Estimated volume fraction is ' num2str(vs(ii, jj)) ' +/- ' num2str(sqrt(var_vs(ii, jj))) '.'])
        disp(['Estimated snow density is ' num2str(rhos(ii, jj)) ' +/- ' num2str(sqrt(var_rhos(ii, jj))) ' kg/m3.'])
        disp(['Estimated soot mixing ratio is ' num2str(1e9*Cbcs(ii, jj)) ' +/- ' num2str(1e9*sqrt(var_Cbcs(ii, jj))) ' ppbw.'])

        [rs(ii, jj), var_rs(ii, jj)] = computeGrainRadiusB(...
            gammas_640(ii), gammas_905(jj), ...
            vars_gamma_640(ii), vars_gamma_905(jj), ...
            vs(ii,jj), Cbcs(ii,jj), var_vs(ii,jj), var_Cbcs(ii,jj), ...
            lambda_640, n_ice_640, k_ice_640, ...
            lambda_905, n_ice_905, k_ice_905);

        disp(['Estimated grain radius is ' num2str(1e6*rs(ii,jj)) ' +/- ' num2str(1e6*sqrt(var_rs(ii,jj))) ' um.'])

    end
end

figure; imagesc(100*ss_905, 100*ss_640, vs);
title('v_*')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar
%clim([0 0.6])

figure; imagesc(100*ss_905, 100*ss_640, 1e9*Cbcs);cd
title('C_{bc} (ppbw)')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar
%clim([0 600])

figure; imagesc(100*ss_905, 100*ss_640, 1e6*rs);
title('r_*')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar
%clim([0 600])

range_vfrac = [0 1];
num_vfrac = 300;
range_Cbc = 1e-9*[0.2 2000];
num_Cbc = 300;
range_r = 1e-6*[10 2000];
num_r = 300;

% 905-only estimates
vs_905 = zeros(size(ix_ss_905));
rs_905 = zeros(size(ix_ss_905));

for ii = 1:length(ix_ss_905)

    [vs_905(ii), rs_905(ii)] = ...
        computeVolFracAndRadiusB(betas_905(ii), gammas_905(ii), ...
        lambda_905, n_ice_905, k_ice_905); 
end