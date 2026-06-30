function [r, var_r] = computeGrainRadiusB(...
    gamma1, gamma2, var_gamma1, var_gamma2, ...
    v, Cbc, var_v, var_Cbc, ...
    lambda1, n_ice1, k_ice1, ...
    lambda2, n_ice2, k_ice2)
% computeGrainRadiusB.m
% Connor Henley
% 2/21/2024
%
% Compute grain radius from fitted gamma (rate of spatial spread) 
% parameters and previously computed ice volume fraction and black carbon 
% concentration  This functions implements Eq. 19 from text.  Also computes 
% grain radius uncertainty via error propagation from inputs.
%
% Inputs:
% gamma1 =  Spatial spread rate parameter (gamma = 2*D*c) for wavelength #1
% gamma2 =  Spatial spread rate parameter (gamma = 2*D*c) for wavelength #2
% var_gamma1 = Uncertainty in gamma1 parameter
% var_gamma2 = Uncertainty in gamma2 parameter
% v = Estimated ice volume fraction (unitless)
% Cbc = Estimated mass mixing ratio of black carbon in snow
% var_v =  Variance in v estimate
% var_Cbc = Variance in Cbc estimate
% lambda1 = Wavelength #1 (m)
% n_ice1 = Ice refractive index at wavelength #1
% k_ice1 = Imag. component of refr. index of ice at wavelength #1
% lambda2 = Wavelength #2 (m)
% n_ice2 = Ice refractive index at wavelength #2
% k_ice2 = Imag. component of refr. index of ice at wavelength #2
%
%
% Outputs:
% r = Estimated grain radius (m)
% var_r =  Variance in r estimate

%% Define physical parameters.
c0 = 299792458; % Speed of light (m/s)
rho_ice = 916.5; % kg / m3 at T = -1 C, P = 1 atm
B = 1.7; % Enhancement factor for random two-phase medium
f = B-1; % to simplify notation
g = 0.825; % Approximate scattering asymmetry parameter for randoom two-phase medium

beta_bc_ref = 6500;  % m^2/kg
lambda_ref = 600E-9; % From Doherty et al.
beta_bc1 = beta_bc_ref*(lambda1/lambda_ref)^-1.1;
beta_bc2 = beta_bc_ref*(lambda2/lambda_ref)^-1.1;

%% Compute r from first gamma estimate.
a1 = 4*pi*B*k_ice1/lambda1;
b1 = rho_ice*beta_bc1;
d1 = n_ice1*B - 1;
e1 = (1-g)*3/2;

g1 = 2*c0/(3*gamma1*(v+d1*v^2));
h1 = a1 + b1*Cbc*(1+f*v);

r1 = e1/( g1 - h1);
dr1_dgamma1 = (e1/gamma1)*g1/(g1-h1)^2;
dr1_dv = (e1/(g1-h1)^2)*((1/v + d1/(1 + d1*v))*g1+b1*f*Cbc);
dr1_dCbc = e1*b1*(1+f*v)/(g1-h1)^2;
var_r1 = var_gamma1*(dr1_dgamma1)^2 + var_v*(dr1_dv)^2 + var_Cbc*(dr1_dCbc)^2;

%% Compute r from second gamma estimate.

a2 = 4*pi*B*k_ice2/lambda2;
b2 = rho_ice*beta_bc2;
d2 = n_ice2*B - 1;
e2 = (1-g)*3/2;

g2 = 2*c0/(3*gamma2*(v+d2*v^2));
h2 = a2 + b2*Cbc*(1+f*v);

r2 = e2/( g2 - h2);
dr2_dgamma2 = (e2/gamma2)*g2/(g2-h2)^2;
dr2_dv = (e2/(g2-h2)^2)*((1/v + d2/(1 + d2*v))*g2+b2*f*Cbc);
dr2_dCbc = e2*b2*(1+f*v)/(g2-h2)^2;
var_r2 = var_gamma2*(dr2_dgamma2)^2 + var_v*(dr2_dv)^2 + var_Cbc*(dr2_dCbc)^2;

%% Take uncertainty-weighted average of both estimates.

r = (r1/var_r1 + r2/var_r2)/(1/var_r1 + 1/var_r2);
var_r = 1/(1/var_r1 + 1/var_r2);

end