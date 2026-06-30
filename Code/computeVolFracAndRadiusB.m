function [vfrac, r] = computeVolFracAndRadiusB(beta, gamma, lambda, n_ice, k_ice)
% computeVolFracAndRadiusB.m
% Connor Henley
% 2/21/2024
%
% Compute ice volume fraction and grain radius using curve fit parameters 
% from just one wavelength.  Assumes that absorption due to black carbon 
% and other impurities is negligible.  This functions implements Eqs. 20
% and 21 from text.

% Inputs:
% beta =  Exponential decay parameter (beta = mu_a*c)
% gamma =  Spatial spread rate parameter (gamma = 2*D*c)
% lambda = Wavelength (m)
% n_ice = Ice refractive index
% k_ice = Imag. component of refr. index of ice
%
% Outputs:
% vfrac = Estimated ice volume fraction (unitless)
% r = Estimated grain radius (m)

c0 = 299792458; % Speed of light (m/s)
B = 1.7; % Enhancement factor for random two-phase medium
g = 0.825; % Approximate scattering asymmetry parameter for randoom two-phase medium

a = 4*pi*B*k_ice/lambda;
d = n_ice*B - 1;
e = (1-g)*3/2;

vfrac = beta./(a*c0 - beta*d);
r = e./(2*c0/( 3*gamma*vfrac*(1 + d*vfrac) ) - a);

end