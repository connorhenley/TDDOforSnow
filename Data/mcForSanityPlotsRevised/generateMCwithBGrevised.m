clear all

%%
suffix = 'run_3';
simdatafolder = 'C:\Users\dolor\SnowLiDARMonteCarlo\mcForSanityPlotsRevised\';
radialHistosMC = csvread([simdatafolder 'radialHistos_' suffix '.csv']);

tmin = 0.0;
tmax = 400E-9;
tbin = 16e-12;

smin = 0.0;
smax = 1.0;
sbin = 0.01;

% Time and space bins
ts = tbin/2 + 0:tbin:(tmax - tbin);
ss = smin:sbin:smax;
ss = ss(2:end);
%ss = ss(1:end-1);
%ss = ss + sbin/2; 

start_time_mc = tbin;
bmin_mc = round(start_time_mc/tbin);
end_time_mc = 400e-9;
bmax_mc = round(end_time_mc/tbin)-1;

start_dist_mc = sbin;
sbmin_mc = round(start_dist_mc/sbin);
end_dist_mc = 0.1; % Incrased xmax to account for increase in 
sbmax_mc = round(end_dist_mc/sbin);

%%
%psnr = 947; % 640 nm, s = 10 cm, 01/17 collect
%psnr = 338; % 640 nm, s = 10 cm, 01/24 collect
%psnr = 649; % 905 nm, s = 7 cm, 01/17 collect
psnr = 441; % 905 nm, s = 7 cm, 01/24 collect
bgs = max(radialHistosMC, [], 2)/psnr;

bb_mc = zeros(size(radialHistosMC(sbmin_mc:sbmax_mc, bmin_mc:bmax_mc)));
for ii = 1:size(bb_mc, 1)
    bb_mc(ii, :) = poissrnd(bgs(ii), 1, size(bb_mc, 2));
end

yy_mc = radialHistosMC(sbmin_mc:sbmax_mc, bmin_mc:bmax_mc) + bb_mc;
tt_mc = ts(bmin_mc:bmax_mc);
ss_mc = ss(sbmin_mc:sbmax_mc);
noise_gate_start_mc = round(300e-9/tbin);
noise_gate_stop_mc = size(yy_mc, 2);
rrbb_mc = mean(yy_mc(:, noise_gate_start_mc:noise_gate_stop_mc), 2);

save([simdatafolder 'sim_w_BG_' suffix '.mat'], 'yy_mc', 'tt_mc', 'ss_mc', ...
    'rrbb_mc', 'noise_gate_start_mc', 'noise_gate_stop_mc', ...
    'tmin', 'tmax', 'tbin', 'smin', 'smax', 'sbin')