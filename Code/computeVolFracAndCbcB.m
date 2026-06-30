function [v, Cbc, var_v, var_Cbc] = computeVolFracAndCbcB(beta1, beta2, ...
    lambda1, n_ice1, k_ice1, var_beta1, ...
    lambda2, n_ice2, k_ice2, var_beta2)
% computeVolFracAndCbcB.m
% Connor Henley
% 2/21/2024
%
% Compute ice volume fraction and concentration of black carbon from fitted
% beta (exponential decay) parameters.  This functions implements Eqs. 17
% and 18 from text.  Also computes uncertainty in snow property estimates
% via error propagation of fit parameter uncertainties.
%
% Inputs:
% beta1 =  Exponential decay parameter (beta = mu_a*c) for wavelength #1
% beta2 =  Exponential decay parameter (beta = mu_a*c) for wavelength #2
% lambda1 = Wavelength #1 (m)
% n_ice1 = Ice refractive index at wavelength #1
% k_ice1 = Imag. component of refr. index of ice at wavelength #1
% var_beta1 = Uncertainty in beta1 parameter
% lambda2 = Wavelength #2 (m)
% n_ice2 = Ice refractive index at wavelength #2
% k_ice2 = Imag. component of refr. index of ice at wavelength #2
% var_beta2 = Uncertainty in beta2 parameter
%
%
% Outputs:
% v = Estimated ice volume fraction (unitless)
% Cbc = Estimated mass mixing ratio of black carbon in snow
% var_v =  Variance in v estimate
% var_Cbc = Variance in Cbc estimate

c0 = 299792458; % Speed of light (m/s)
rho_ice = 916.5; % kg / m3 at T = -1 C, P = 1 atm
B = 1.7; % Enhancement factor for random two-phase medium

beta_bc_ref = 6500;  % m^2/kg
lambda_ref = 600E-9; % From Doherty et al.
beta_bc1 = beta_bc_ref*(lambda1/lambda_ref)^-1.1;
beta_bc2 = beta_bc_ref*(lambda2/lambda_ref)^-1.1;

a1 = 4*pi*B*k_ice1/lambda1;
b1 = rho_ice*beta_bc1;
d1 = n_ice1*B - 1;

a2 = 4*pi*B*k_ice2/lambda2;
b2 = rho_ice*beta_bc2;
d2 = n_ice2*B - 1;

v = (b2*beta1 - b1*beta2)/(c0*a1*b2 - c0*a2*b1 - d1*b2*beta1 + d2*b1*beta2);

f = B-1;

Cbc = ((1/v + d1)*beta1 - c0*a1) / (c0*b1*(1+f*v));

dBeta1dv = c0*(a1 + b1*Cbc*(1+f*v))/(1 + d1*v)^2 + ...
    b1*Cbc*f*v/(1 + d1*v);
dBeta1dCbc = c0*b1*(1+f*v)*v/(1 + d1*v);
dBeta2dv = c0*(a2 + b2*Cbc*(1+f*v))/(1 + d2*v)^2 + ...
    b2*Cbc*f*v/(1 + d2*v);
dBeta2dCbc = c0*b2*(1+f*v)*v/(1 + d2*v);

% Jacobian of beta1, beta2 vs v, Cbc
J_beta = [dBeta1dv dBeta1dCbc; ...
          dBeta2dv dBeta2dCbc];

% Jacobian of v, Cbc vs beta1, beta2
J_vc = inv(J_beta);

% Compute variance through error propagation
var_v = var_beta1*J_vc(1, 1)^2 + var_beta2*J_vc(1, 2)^2;
var_Cbc = var_beta1*J_vc(2, 1)^2 + var_beta2*J_vc(2, 2)^2;


end