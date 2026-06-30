% Inputs for 1/17 experiments

datafile640 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_021623\data640_021623.txt';
datafile905 = 'C:\Users\dolor\SnowLiDARMonteCarlo\Experiments_021623\data905_021623.txt';
ch_t0_640 = 1;
ch_t0_905 = 1;

%%

bin_size_640 = 16e-12; % seconds
num_bins_640 = round(75e-9/bin_size_640); 
ix_ss_640 = [2 3 4 5];  % spatial index of histogram to be fit
ss_640 = [0.04 0.06 0.08 0.10]; % meters
fit_start_times_640 = 1e-9*[2.1 4.0 6.0 8.2]; % seconds, current rule of thumb
% is to start fit at apparent position of the diffusion signal peak
% (excluding interference).  Exceptions can be made when peak is distorted
% by interference.

noise_start_640 = 20000;
noise_stop_640 = 25000;

%%

bin_size_905 = 16e-12; % seconds
num_bins_905 = round(25e-9/bin_size_905);
ix_ss_905 = [2 3 4 5]; % spatial index of histogram to be fit
ss_905 = [.04 .05 .06 .07]; % meters
fit_start_times_905 = 1e-9*[1.5 1.8 2.7 3.1]; % seconds

noise_start_905 = 20000;
noise_stop_905 = 25000;