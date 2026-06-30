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

prev_results_file = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_030723\SRange_300x300_1000ppbw.mat';
load(prev_results_file, 'datafile640', 'datafile905')

data640 = readmatrix(datafile640, 'NumHeaderLines', 10);
ch_t0_640 = 1; % Channel that contains data 
% where laser directly illuminates detector FOV region, and snow surface 
% in this region is usually covered with opaque surface (e.g. wooden 
% ruler).  use this to find "bin zero" of remaining channels.
[~, ix_t0_640] = max(data640(:, ch_t0_640)); 
if size(data640, 1) > 25000
    data640((25001):end, :) = [];
end

ch_t0_905 = 1;
data905 = readmatrix(datafile905, 'NumHeaderLines', 10);
[~, ix_t0_905] = max(data905(:, ch_t0_905));

%% Process 640 nm data

load(prev_results_file, 'bin_size_640', ...
                        'num_bins_640', ...
                        'ix_ss_640', ...
                        'ss_640', ...
                        'fit_start_times_640',...
                        'noise_start_640', ...
                        'noise_stop_640')
% bin_size_640 = 16e-12; % seconds
% num_bins_640 = round(75e-9/bin_size_640); 
% ix_ss_640 = [2 3 4 5];  % spatial index of histogram to be fit
% ss_640 = [0.04 0.06 0.08 0.10]; % meters
% fit_start_times_640 = 1e-9*[2.1 4.0 6.0 8.2]; % seconds, current rule of thumb
% % is to start fit at apparent position of the diffusion signal peak
% % (excluding interference).  Exceptions can be made when peak is distorted
% % by interference.
% 
% noise_start_640 = 20000;
% noise_stop_640 = 25000;
range_beta_640 = [5e6 4e9];
range_gamma_640 = [4.4e3 3e7];
range_delta_640 = [(3*range_gamma_640(1)/(2*c))^2 ...
                    (3*range_gamma_640(2)*n_ice_640/(2*c))^2];
LUT_size_640 = [50 50 50];
num_recursions_640 = 4;
num_recursive_delta_640 = 25;
recursive_LUT_size = [LUT_size_640(1) LUT_size_640(2) num_recursive_delta_640];
llebcfbc640s = zeros(LUT_size_640(1), LUT_size_640(2), num_recursions_640, length(ix_ss_640));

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

for ii = 1:length(ix_ss_640)

    ix_ss = ix_ss_640(ii);
    ss = ss_640(ii);

    yy_640 = data640(ix_t0_640:(ix_t0_640+num_bins_640-1), ix_ss)';
    bg_640 = mean(data640(noise_start_640:noise_stop_640, ix_ss));
    tt_640 = bin_size_640*(0:(length(yy_640)-1));

    fit_start = fit_start_times_640(ii);

    disp(['Wavelength = 640 nm, s = ' num2str(100*ss) ' cm, tmin = ' num2str(1e9*fit_start)])

    [alpha_640, beta_640, gamma_640, delta_640, llebcf] = ...
        lossTableFn(yy_640, tt_640, ss, bg_640, ...
            range_beta_640, range_gamma_640, range_delta_640, LUT_size_640, ...
            fit_start, bin_size_640, n_ice_640, true);

    llebcfbc640s(:, :, 1, ii) = llebcf;

    disp(['alpha = ' num2str(alpha_640)])
    disp(['beta = ' num2str(beta_640)])
    disp(['gamma = ' num2str(gamma_640)])
    disp(['delta = ' num2str(delta_640)])

    beta_min = range_beta_640(1);
    beta_max = range_beta_640(2);
    gamma_min = range_gamma_640(1);
    gamma_max = range_gamma_640(2);
    
    for jj = 1:(num_recursions_640-1)

        disp(['Recursion ' num2str(jj)])
    
        cell_beta = (log10(beta_max) - log10(beta_min) )/(LUT_size_640(1) - 1);
        beta_min = 10^(log10(beta_640)-2*cell_beta);
        beta_max = 10^(log10(beta_640)+2*cell_beta);
        
        cell_gamma = (log10(gamma_max) - log10(gamma_min) )/(LUT_size_640(2) - 1);
        gamma_min = 10^(log10(gamma_640)-2*cell_gamma);
        gamma_max = 10^(log10(gamma_640)+2*cell_gamma);
        
        delta_min = (3*gamma_min/(2*c))^2;
        delta_max = (3*gamma_max*n_ice_640/(2*c))^2;
        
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

    alphas_640(ii) = alpha_640;
    betas_640(ii) = beta_640;
    gammas_640(ii) = gamma_640;
    deltas_640(ii) = delta_640;
    
    bmin = round(fit_start/bin_size_640);
    bmax = length(tt_640);
    
    [L_640(ii), grad_L_640(:, ii), H_L_640(:, :, ii)] = ...
        lossDerivatives([alpha_640; beta_640; gamma_640; delta_640], ...
            ss, tt_640, yy_640, bg_640, true, bmin, bmax);

    Sigma_L = inv(squeeze(H_L_640(:, :, ii)));
    Sigma_L_640(:, :, ii) = Sigma_L;
    vars_alpha_640(ii) = Sigma_L_640(1, 1, ii);
    vars_beta_640(ii) = Sigma_L_640(2, 2, ii);
    vars_gamma_640(ii) = Sigma_L_640(3, 3, ii);
    vars_delta_640(ii) = Sigma_L_640(4, 4, ii);

    toc;

end

%% Process 905 nm data

load(prev_results_file, 'bin_size_905', ...
                        'num_bins_905', ...
                        'ix_ss_905', ...
                        'ss_905', ...
                        'fit_start_times_905',...
                        'noise_start_905', ...
                        'noise_stop_905')

% bin_size_905 = 16e-12; % seconds
% num_bins_905 = round(25e-9/bin_size_905);
% ix_ss_905 = [2 3 4 5]; % spatial index of histogram to be fit
% ss_905 = [.04 .05 .06 .07]; % meters
% fit_start_times_905 = 1e-9*[1.5 1.8 2.7 3.1]; % seconds
% 
% noise_start_905 = 20000;
% noise_stop_905 = 25000;

range_beta_905 = [2e7 4e9];
range_gamma_905 = [4.4e3 3.3E7];
range_delta_905 = [(3*range_gamma_905(1)/(2*c))^2 ...
                    (3*range_gamma_905(2)*n_ice_905/(2*c))^2];
LUT_size_905 = [50 50 50];
num_recursions_905 = 4;
num_recursive_delta_905 = 25;
recursive_LUT_size = [LUT_size_905(1) LUT_size_905(2) num_recursive_delta_905];
llebcfbc905s = zeros(LUT_size_905(1), LUT_size_905(2), num_recursions_905, length(ix_ss_905));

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

for ii = 1:length(ix_ss_905)

    ix_ss = ix_ss_905(ii);
    ss = ss_905(ii);

    yy_905 = data905(ix_t0_905:(ix_t0_905+num_bins_905-1), ix_ss)';
    bg_905 = mean(data905(noise_start_905:noise_stop_905, ix_ss));
    tt_905 = bin_size_905*(0:(length(yy_905)-1));

    fit_start = fit_start_times_905(ii);

    disp(['Wavelength = 905 nm, s = ' num2str(100*ss) ' cm, tmin = ' num2str(1e9*fit_start)])

    [alpha_905, beta_905, gamma_905, delta_905, ~] = ...
        lossTableFn(yy_905, tt_905, ss, bg_905, ...
            range_beta_905, range_gamma_905, range_delta_905, LUT_size_905, ...
            fit_start, bin_size_905, n_ice_905, true);

    llebcfbc905s(:, :, 1, ii) = llebcf;

    disp(['alpha = ' num2str(alpha_905)])
    disp(['beta = ' num2str(beta_905)])
    disp(['gamma = ' num2str(gamma_905)])
    disp(['delta = ' num2str(delta_905)])

    beta_min = range_beta_905(1);
    beta_max = range_beta_905(2);
    gamma_min = range_gamma_905(1);
    gamma_max = range_gamma_905(2);
    
    for jj = 1:(num_recursions_905-1)

        disp(['Recursion ' num2str(jj)])
    
        cell_beta = (log10(beta_max) - log10(beta_min) )/(LUT_size_905(1) - 1);
        beta_min = 10^(log10(beta_905)-2*cell_beta);
        beta_max = 10^(log10(beta_905)+2*cell_beta);
        
        cell_gamma = (log10(gamma_max) - log10(gamma_min) )/(LUT_size_905(2) - 1);
        gamma_min = 10^(log10(gamma_905)-2*cell_gamma);
        gamma_max = 10^(log10(gamma_905)+2*cell_gamma);
        
        delta_min = (3*gamma_min/(2*c))^2;
        delta_max = (3*gamma_max*n_ice_640/(2*c))^2;
        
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

    alphas_905(ii) = alpha_905;
    betas_905(ii) = beta_905;
    gammas_905(ii) = gamma_905;
    deltas_905(ii) = delta_905;
    
    bmin = round(fit_start/bin_size_905);
    bmax = length(tt_905);
    
    [L_905(ii), grad_L_905(:, ii), H_L_905(:, :, ii)] = ...
        lossDerivatives([alpha_905; beta_905; gamma_905; delta_905], ...
            ss, tt_905, yy_905, bg_905, true, bmin, bmax);

    Sigma_L = inv(squeeze(H_L_905(:, :, ii)));
    Sigma_L_905(:, :, ii) = Sigma_L;
    vars_alpha_905(ii) = Sigma_L_905(1, 1, ii);
    vars_beta_905(ii) = Sigma_L_905(2, 2, ii);
    vars_gamma_905(ii) = Sigma_L_905(3, 3, ii);
    vars_delta_905(ii) = Sigma_L_905(4, 4, ii);

end

%% Determine snow density and soot mixing ratio

% Took mean of values over a feasible range of snow properties
Qavr_640 = 0.4142;
Qs_640 = 2.0053;
g_640 = 0.8926;

Qavr_905 = 10.2511;
Qs_905 = 1.9917;
g_905 = 0.8953;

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
            computeVolFracAndCbc(betas_640(ii), betas_905(jj), ...
                lambda_640, n_ice_640, Qavr_640, vars_beta_640(ii), ...
                lambda_905, n_ice_905, Qavr_905, vars_beta_905(jj));

        rhos(ii, jj) = rho_air + vs(ii, jj)*(rho_ice - rho_air);
        var_rhos(ii, jj) = var_vs(ii, jj)*(rho_ice - rho_air)^2;

        disp(['Estimated volume fraction is ' num2str(vs(ii, jj)) ' +/- ' num2str(sqrt(var_vs(ii, jj))) '.'])
        disp(['Estimated snow density is ' num2str(rhos(ii, jj)) ' +/- ' num2str(sqrt(var_rhos(ii, jj))) ' kg/m3.'])
        disp(['Estimated soot mixing ratio is ' num2str(1e9*Cbcs(ii, jj)) ' +/- ' num2str(1e9*sqrt(var_Cbcs(ii, jj))) ' ppbw.'])

        [rs(ii, jj), var_rs(ii, jj)] = computeGrainRadius(...
            gammas_640(ii), gammas_905(jj), ...
            vars_gamma_640(ii), vars_gamma_905(jj), ...
            vs(ii,jj), Cbcs(ii,jj), var_vs(ii,jj), var_Cbcs(ii,jj), ...
            lambda_640, n_ice_640, Qavr_640, Qs_640, g_640, ...
            lambda_905, n_ice_905, Qavr_905, Qs_905, g_905);

        disp(['Estimated grain radius is ' num2str(1e6*rs(ii,jj)) ' +/- ' num2str(1e6*sqrt(var_rs(ii,jj))) ' um.'])

    end
end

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

range_vfrac = [0 1];
num_vfrac = 300;
range_Cbc = 1e-9*[0.2 2000];
num_Cbc = 300;
range_r = 1e-6*[10 2000];
num_r = 300;

% 905-only estimates
vs_905 = zeros(size(ix_ss_905));
rs_905 = zeros(size(ix_ss_905));
vs_905beta = zeros(size(ix_ss_905));

for ii = 1:length(ix_ss_905)

    [vs_905(ii), rs_905(ii), vs_905beta(ii)] = ...
        lookupVolFracAndRadius( betas_905(ii), gammas_905(ii), ...
        range_vfrac, num_vfrac, range_r, num_r, ...
        n_ice_905, Qavr_905, Qs_905, g_905, false);

end

toc;