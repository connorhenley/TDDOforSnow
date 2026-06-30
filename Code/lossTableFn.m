function [alpha_fit, beta_fit, gamma_fit, delta_fit, LLebcf_bc] = lossTableFn(...
    yy, tt, ss, bg, ...
    range_beta, range_gamma, range_delta, LUT_size, ...
    start_time, bin_size, n_ice, plot_flag)
% lossTableFn.m
% Connor Henley
% 4/24/2023
%
%  Performs a grid search for fit parameters (alpha, beta, gamma, delta)
%  that minimize a Poisson Log-Likelihood loss function.

% Inputs:
% yy = Measured histogram of photon counts
% tt = Histogram time-bin values (sec)
% ss = Source-detector seperation (m)
% bg = Average per-bin background counts in yy  
% range_beta = Lookup table bounds, beta = mu_a*c. [min max]
% range_gamma = Lookup table bounds, gamma = 2*D*c. [min max]
% range_delta =  Lookup table bounds, delta = z_0^2 [min max]
% LUT_size =  Dimensions of lookup table
% start_time =  Curve fit start time (sec)
% bin_size =  Time-bin size (sec)
% n_ice =  Ice refractive index
% plot_flag = Generate plots if plotflag == true

% Outputs:
% alpha_fit = Best fit alpha (scaling constant)
% beta_fit = Best fit beta
% gamma_fit = Best fit gamma
% delta_fit = Best fit delta
% LLebcf_bc = Two-dimensional log-likelihood as a function of candidate 
%   beta, gamma values.  For each combination of (alpha, beta), the 
%   minimum log-likelihood among all candidate (delta) values is reported.

c0 = 299792458; % Speed of light (m/s)

% Diffusion curve function
ebcf = @(t, s, a, b, c, d) (4*a/3)*d.*((c*t).^-2.5)...
    .*exp(-b*t)...
    .*exp(-(s.^2 + d)./(2*c*t))...
    .*(1 + (7/3)*exp(-20*d./(9*c*t)));

% Log-likelihood function
logLike = @(R, y) sum(R - y.*log(R), 'all', 'omitnan');

%start_time = 2.5e-9; %[tbin/tz0, 10:10:100]*tz0;
bmin = round(start_time/bin_size); % Curve fit, first time bin index
bmax = length(tt); % Curve fit, last time bin index

%ix_ss = 10;
%ss = ss_mc(10);

% Generate log-spaced candidate beta values 
beta_min = range_beta(1); %2e7;
beta_max = range_beta(2); %4e9;
num_beta = LUT_size(1);
betas = logspace(log10(beta_min), log10(beta_max), num_beta);

% Generate log-spaced candidate gamma values 
gamma_min = range_gamma(1); %4.4e3;
gamma_max = range_gamma(2); %3.6e8;
num_gamma = LUT_size(2); %100;
gammas = logspace(log10(gamma_min), log10(gamma_max), num_gamma);

% Generate log-spaced candidate delta values 
delta_min = range_delta(1); %8.5e-10;
delta_max = range_delta(2); %3.3;
num_delta = LUT_size(3); %100;
deltas = logspace(log10(delta_min), log10(delta_max), num_delta);

% Inititate curve fit log-likelihood loss table.
LLebcf = zeros(num_beta, num_gamma, num_delta);
%delta_exists = true(num_beta, num_gamma, num_delta);

for ii = 1:num_beta
    if mod(ii, 10) == 0
        disp(ii)
    end
    for jj = 1:num_gamma
        for kk = 1:num_delta
            % Only compute loss for physically valid delta values
            delta_low = (3*gammas(jj)/(2*c0))^2;
            delta_high = (3*n_ice*gammas(jj)/(2*c0))^2;
            if deltas(kk) < delta_low || deltas(kk) > delta_high
                LLebcf(ii, jj, kk) = nan;
                %delta_exists(ii, jj, kk) = false;
            else

                % Normalized (alpha = 1) diffusion curve for candidate parameter values
                Rebcf = ebcf(tt, ss, 1, betas(ii), gammas(jj), deltas(kk));

                % Estimate scaling constant from measurement
                alpha = (sum(yy(bmin:bmax)) - (bmax-bmin+1)*bg)...
                    ./ sum(Rebcf(bmin:bmax), 2);
                
                % Evaluate log-likelihood loss for candidate diffusion curve
                LLebcf(ii, jj, kk) = logLike(alpha*Rebcf(bmin:bmax)+bg, yy(bmin:bmax));
            end
        end
    end
end

% Add factorial term to produce valid Poisson log likelihood
sumYYfact = sum(gammaln(yy+1));
LLebcf = LLebcf + sumYYfact;

LLebcf_bc = min(LLebcf, [], 3, 'omitnan'); % Report minimum LL across delta axis
[ix_beta, ix_gamma] = find(LLebcf_bc == min(LLebcf_bc(:))); % Find beta, gamma with minimum LL
beta_fit = betas(ix_beta); % Best fit beta
gamma_fit = gammas(ix_gamma); % Best fit gamma
[~, ix_delta] = min(LLebcf(ix_beta, ix_gamma, :), [], 'omitnan');
delta_fit = deltas(ix_delta); % Best fit delta

% Plots for evaluation and debugging
if plot_flag
    figure; imagesc(log10(gammas), log10(betas), LLebcf_bc-min(LLebcf_bc(:)))
    colorbar;
    set(gca, 'ColorScale','log')
    xlabel('log_{10}\gamma')
    ylabel('log_{10}\beta')
    title('Loss - min(Loss)')
    hold on; scatter(log10(gammas(ix_gamma)), log10(betas(ix_beta)), 'r*')
end

Rebcf_fit = ebcf(tt, ss, 1, beta_fit, gamma_fit, delta_fit);
alpha_fit = (sum(yy(bmin:bmax)) - (bmax-bmin+1)*bg)...
     ./ sum(Rebcf_fit(bmin:bmax), 2);

if plot_flag
    figure; semilogy(1e9*tt, yy, 'Linewidth', 1)
    hold on; semilogy(1e9*tt, alpha_fit*Rebcf_fit + bg, 'Linewidth', 1)
    hold on; xline(1e9*start_time, 'k--')
    xlabel('Time (ns)')
    ylabel('Counts')
    legend({'Data', 'Fit', 'Fit start'})
    grid on
end

disp('Done')

end