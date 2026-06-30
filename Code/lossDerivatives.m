function [L, grad_L, H_L] = lossDerivatives(params, ss, tt, yy, bb, ...
    compute_L, bmin, bmax)
% lossDerivatives.m
% Connor Henley
% 4/14/2023
%
% Compute poisson log-likelihood loss that quanitifies goodness of fit of
% photon diffusion model to measured histogram.  Also computes gradients and
% Hessians of loss with respect to fit parameters.
%
% Inputs:
%   params = [alpha beta gamma delta]
%   ss = Seperation of point at which pulse enters medium and point at
%       which detector observes light exitting medium.
%   tt = Times of flight for which to evaluate diffusion model.  Times
%       referenced to time light enters turbid medium.
%   yy = Measured histogram of photon counts.
%   bb = Expected number of background counts in each histogram time bin.
%   compute_L = If true, output loss magnitude in addition to gradients and
%       Hessian.
%   bmin = Minimum time bin for loss computation
%   bmax = Maximum time bin for loss computation
%
% Outputs:
%   L = Poisson log-likelihood that model curve matches measured histogram
%   grad_L = Gradient of L with respect to model parameters
%   H_L = Hessian of L with respect to model parameters

alpha = params(1);
beta = params(2);
gamma = params(3);
delta = params(4);

% Copmute time-dependent reflectance curve using photon diffusion model.
[R, dR, ddR] = reflectanceDerivates(beta, gamma, delta, tt, ss);

% Compute fit loss and derivatives
[L, grad_L, H_L] = dLfromdRwithAlpha(alpha, bb, yy, R, dR, ddR, ...
    bmin, bmax, compute_L);

end