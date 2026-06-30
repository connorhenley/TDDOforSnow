% llr_goodness_test.m
% Connor Henley
% 4/28/2023
%
% Computes statistics necessary to evaluate goodness of fit of parametric
% diffusion model fits.  Goodness of fit is defined by the "reduced 
% deviance"--that is, the statistical deviance of the measured curve with
% respect to the parametric curve, divided by the number of degrees of
% freedom in the curve fit.  To evaluate deviance, it is assumed that
% photon counts in each histogram time bin follow a Poisson distribution.
%
% This script should be run immediately after the curve fit script 
% (estimateParamsXPwithNestedGridSearch.m or 
% estimateParamsMCwithNestedGridSearchRevised.m) without clearing the
% workspace.
%
% The goodness of fit evaluation is referenced in section 4.1.1 of the
% text.

% Diffusion curve function
ebcf = @(t, s, a, b, c, d) (4*a/3).*d.*((c*t).^-2.5)...
    .*exp(-b*t)...
    .*exp(-(s.^2 + d)./(2*c*t))...
    .*(1 + (7/3)*exp(-20*d./(9*c*t)));
% Deviance function (Poisson)
goodness = @(R, y) 2*sum(y.*log(y./R)+R-y, 'all', 'omitnan');

%% 640 nm

g2_640 = zeros(size(betas_640)); % Computed deviance values
dofs_640 = zeros(size(betas_640)); % Degrees of freedom

for ii = 1:length(betas_640)

    ix_ss = ix_ss_640(ii); % s-d separation index
    ss = ss_640(ii); % s-d separation

    yy_640 = data640(ix_t0_640:(ix_t0_640+num_bins_640-1), ix_ss)'; % Load histogram
    bg_640 = mean(data640(noise_start_640:noise_stop_640, ix_ss)); % Estimate background
    tt_640 = bin_size_640*(0:(length(yy_640)-1)); % Timing bin times.

    fit_start = fit_start_times_640(ii); % Fit start time
    bin_size = bin_size_640; % Time bin size

    bmin = round(fit_start/bin_size); % Min timing bin
    bmax = length(tt_640); % Max timing bin

    disp(['Wavelength = 640 nm, s = ' num2str(100*ss) ' cm, tmin = ' num2str(1e9*fit_start)])
    Rebcf_fit_640 = ebcf(tt_640, ss, ...
        alphas_640(ii), betas_640(ii), ...
        gammas_640(ii), deltas_640(ii)); % Evaluate model curve

    g2_640(ii) = goodness(Rebcf_fit_640(bmin:bmax)+bg_640, yy_640(bmin:bmax)); % Evaluate deviance 
    dofs_640(ii) = bmax - bmin - 4 - 1; % Compute number of degrees of freedom
%     figure; semilogy(1e9*tt_640, yy_640)
%     hold on; semilogy(1e9*tt_640, Rebcf_fit_640+bg_640)
%     title(['640 nm, s =' num2str(ss)])
end

%% 905 nm

g2_905 = zeros(size(betas_905)); % Computed deviance values
dofs_905 = zeros(size(betas_905)); % Degrees of freedom

for ii = 1:length(betas_905)

    ix_ss = ix_ss_905(ii); % s-d separation index
    ss = ss_905(ii); % s-d separation

    yy_905 = data905(ix_t0_905:(ix_t0_905+num_bins_905-1), ix_ss)'; % Load histogram
    bg_905 = mean(data905(noise_start_905:noise_stop_905, ix_ss)); % Estimate background
    tt_905 = bin_size_905*(0:(length(yy_905)-1)); % Timing bin times.

    fit_start = fit_start_times_905(ii); % Fit start time
    bin_size = bin_size_905; % Time bin size

    bmin = round(fit_start/bin_size);
    bmax = length(tt_905);

    disp(['Wavelength = 905 nm, s = ' num2str(100*ss) ' cm, tmin = ' num2str(1e9*fit_start)])
    Rebcf_fit_905 = ebcf(tt_905, ss, ...
        alphas_905(ii), betas_905(ii), ...
        gammas_905(ii), deltas_905(ii)); % Evaluate model curve

    g2_905(ii) = goodness(Rebcf_fit_905(bmin:bmax)+bg_905, yy_905(bmin:bmax)); % Evaluate deviance 
    dofs_905(ii) = bmax - bmin - 4 - 1; % Compute number of degrees of freedom
%     figure; semilogy(1e9*tt_905, yy_905)
%     hold on; semilogy(1e9*tt_905, Rebcf_fit_905+bg_905)
%     title(['905 nm, s =' num2str(ss)])
end

%save('SRange_3003x300_nested_g2tests', 'dofs_640', 'dofs_905', 'g2_640', 'g2_905')