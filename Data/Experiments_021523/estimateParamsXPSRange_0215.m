%% Physical constants
%tic;

c = 299792458; % Speed of light (m/s)
rho_ice = 916.5; % kg / m3 at T = -1 C, P = 1 atm
rho_air = 1.379; % kg / m3 at T = -1 C, P = 1 atm
n_ice_640 = 1.3083;  % Real component of refr. index of ice, 640 nm.
lambda_640 = 640e-9; % Wavelength
n_ice_905 = 1.3031;  % Real component of refr. index of ice, 905 nm.
lambda_905 = 905e-9; % Wavelength

%% Load data

%datafile640 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_011723\data640_011723.txt';
%datafile905 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_011723\data905_011723.txt';
% datafile640 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_012423\data640_012423.txt';
% datafile905 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_012423\data905_012423.txt';
% datafile640 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_012623\data640_012623.txt';
% datafile905 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_012623\data905_012623.txt';
datafile640 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_021523\data640_021523.txt';
datafile905 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_021523\data905_021523.txt';
%datafile640 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_021623\data640_021623.txt';
%datafile905 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_021623\data905_021623.txt';

%fname = 'XP0126';

data640 = readmatrix(datafile640, 'NumHeaderLines', 10);
ch_t0_640 = 1;
[~, ix_t0_640] = max(data640(:, ch_t0_640)); % Ch. 0 always contains data where
% laser directly illuminates detector FOV region, and snow surface in this
% region is covered with opaque surface (e.g. wooden ruler).  use this to
% find "bin zero" of remaining channels.

ch_t0_905 = 1; %6;
data905 = readmatrix(datafile905, 'NumHeaderLines', 10);
%[~, ix_t0_905] = max(data905(:, 1));
[~, ix_t0_905] = max(data905(:, ch_t0_905));

%% Process 640 nm data

bin_size_640 = 16e-12; % seconds
num_bins_640 = round(75e-9/bin_size_640);
ix_ss_640 = [2 3 4 5];  % spatial index of histogram to be fit
ss_640 = [.04 .06 .08 .1]; % meters
fit_start_times_640 = 1e-9*[1.1 2.0 3.1 4.7]; % seconds, current rule of thumb
% is to start fit at apparent position of the diffusion signal peak
% (excluding interference).  Exceptions can be made when peak is distorted
% by interference.

noise_start_640 = 20000;
noise_stop_640 = 25000;

range_beta_640 = [5e6 4e9];
range_gamma_640 = [4.4e3 3e7]; % 3.6e8
range_delta_640 = [8.5e-10 0.05]; % 3.3
LUT_size_640 = [300 300 300];

alphas_640 = zeros(size(ix_ss_640));
betas_640 = zeros(size(ix_ss_640));
gammas_640 = zeros(size(ix_ss_640));
deltas_640 = zeros(size(ix_ss_640));

for ii = 1:length(ix_ss_640)

    ix_ss = ix_ss_640(ii);
    ss = ss_640(ii);

    yy_640 = data640(ix_t0_640:(ix_t0_640+num_bins_640-1), ix_ss)';
    bg_640 = mean(data640(noise_start_640:noise_stop_640, ix_ss));
    tt_640 = bin_size_640*(0:(length(yy_640)-1));

    fit_start = fit_start_times_640(ii);

    disp(['Wavelength = 640 nm, s = ' num2str(100*ss) ' cm, tmin = ' num2str(1e9*fit_start)])

    [alphas_640(ii), betas_640(ii), gammas_640(ii), deltas_640(ii), ~] = lossTableFn(...
        yy_640, tt_640, ss, bg_640, ...
        range_beta_640, range_gamma_640, range_delta_640, LUT_size_640, ...
        fit_start, bin_size_640, n_ice_640, true);
end

%% Process 905 nm data

bin_size_905 = 16e-12; % seconds
num_bins_905 = round(25e-9/bin_size_905);
ix_ss_905 = [2 3 4 5]; %[2 3 4 5 6]; % spatial index of histogram to be fit
ss_905 = [.04 .05 .06 .07]; %[.02 .04 .06 .08 .10]; % meters
fit_start_times_905 = 1e-9*[0.8 1.2 1.5 1.6]; % seconds

noise_start_905 = 20000;
noise_stop_905 = 25000;

range_beta_905 = [2e7 4e9];
range_gamma_905 = [4.4e3 3.3E7]; %3.6e8];
range_delta_905 = [8.5e-10 0.06]; %3.3];
LUT_size_905 = [300 300 300];

alphas_905 = zeros(size(ix_ss_905));
betas_905 = zeros(size(ix_ss_905));
gammas_905 = zeros(size(ix_ss_905));
deltas_905 = zeros(size(ix_ss_905));

for ii = 1:length(ix_ss_905)

    ix_ss = ix_ss_905(ii);
    ss = ss_905(ii);

    yy_905 = data905(ix_t0_905:(ix_t0_905+num_bins_905-1), ix_ss)';
    bg_905 = mean(data905(noise_start_905:noise_stop_905, ix_ss));
    tt_905 = bin_size_905*(0:(length(yy_905)-1));

    fit_start = fit_start_times_905(ii);

    disp(['Wavelength = 905 nm, s = ' num2str(100*ss) ' cm, tmin = ' num2str(1e9*fit_start)])

    [alphas_905(ii), betas_905(ii), gammas_905(ii), deltas_905(ii), ~] = lossTableFn(...
        yy_905, tt_905, ss, bg_905, ...
        range_beta_905, range_gamma_905, range_delta_905, LUT_size_905, ...
        fit_start, bin_size_905, n_ice_905, true);

end

%% Determine snow density and soot mixing ratio

% Took mean of values over a feasible range of snow properties
Qavr_640 = 0.4142;
Qs_640 = 2.0053;
g_640 = 0.8926;

Qavr_905 = 10.2511;
Qs_905 = 1.9917;
g_905 = 0.8953;

range_vfrac = [0 1];
num_vfrac = 100;
range_Cbc = 1e-9*[0.2 2000];
num_Cbc = 100;
range_r = 1e-6*[10 2000];
num_r = 100;

vfrac_ests = zeros(length(ix_ss_640), length(ix_ss_905));
Cbc_ests = zeros(length(ix_ss_640), length(ix_ss_905));
rho_ests = zeros(length(ix_ss_640), length(ix_ss_905));
r_ests = zeros(length(ix_ss_640), length(ix_ss_905));

for ii = 1:length(ix_ss_640)
    for jj = 1:length(ix_ss_905)

        disp(['s640 = ' num2str(ss_640(ii)) ' cm, s905 = ' num2str(ss_905(jj)) ' cm.'])

        [vfrac_ests(ii, jj), Cbc_ests(ii, jj)] = lookupVolFracAndCbc(betas_640(ii), betas_905(jj), ...
            range_vfrac, num_vfrac, range_Cbc, num_Cbc, ...
            lambda_640, n_ice_640, Qavr_640, lambda_905, n_ice_905, Qavr_905, true);

        rho_ests(ii, jj) = rho_air + vfrac_ests(ii, jj)*(rho_ice - rho_air);

        disp(['Estimated volume fraction is ' num2str(vfrac_ests(ii, jj))])
        disp(['Estimated snow density is ' num2str(rho_ests(ii, jj))])
        disp(['Estimated soot mixing ratio is ' num2str(Cbc_ests(ii, jj))])

        r_ests(ii, jj) = lookupGrainRadius( gammas_640(ii), gammas_905(jj), ...
            vfrac_ests(ii, jj), Cbc_ests(ii, jj), range_r, num_r, ...
            lambda_640, n_ice_640, Qavr_640, Qs_640, g_640, ...
            lambda_905, n_ice_905, Qavr_905, Qs_905, g_905, true);

        disp(['Estimated grain radius is ' num2str(r_ests(ii, jj))])

    end
end

figure; imagesc(100*ss_905, 100*ss_640, vfrac_ests);
title('v_*')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar

figure; imagesc(100*ss_905, 100*ss_640, Cbc_ests);
title('C_{bc}')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar

figure; imagesc(100*ss_905, 100*ss_640, r_ests);
title('r_*')
xlabel('s_{905} (cm)')
ylabel('s_{640} (cm)')
colorbar

%toc;

% 905-only estimates

vfrac_ests_905 = zeros(size(ix_ss_905));
r_ests_905 = zeros(size(ix_ss_905));
vfrac_ests_905beta = zeros(size(ix_ss_905));

for ii = 1:length(ix_ss_905)

    [vfrac_ests_905(ii), r_ests_905(ii), vfrac_ests_905beta(ii)] = ...
        lookupVolFracAndRadius( betas_905(ii), gammas_905(ii), ...
        range_vfrac, num_vfrac, range_r, num_r, ...
        n_ice_905, Qavr_905, Qs_905, g_905, false);

end
