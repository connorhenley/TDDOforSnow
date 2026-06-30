function [L, grad_L, H_L] = dLfromdRwithAlpha(alpha, bb, yy, R, dR, ddR, ...
    bmin, bmax, compute_L)
% dLfromdRwithAlpha.m
% Connor Henley
% 4/14/2023
%
% Computes poisson loss (Eq. 16) of diffusion curve fit as well as it's 
% derivative and Hessian using input measurements as well as model output 
% and its derivatives.
%
% Inputs:
%   alpha = Scaling constant of photon diffusion model.
%   bb = Expected number of background counts in each histogram time bin.
%   yy = Measured histogram of photon counts.
%   compute_L = If true, output loss magnitude in addition to gradients and
%       Hessian.
%   R = Time-dependent reflectance of medium (model output)
%   dR = Gradient of R with respect to model parameters beta, gamma, delta
%   ddR = Hessian of R with respect to model parameters beta, gamma, delta
%   bmin = Minimum time bin for loss computation
%   bmax = Maximum time bin for loss computation
%   compute_L = If true, output loss magnitude in addition to gradients and
%       Hessian.
%
% Outputs:
%   L = Poisson log-likelihood that model curve matches measured histogram
%   grad_L = Gradient of L with respect to model parameters
%   H_L = Hessian of L with respect to model parameters

ixs = bmin:bmax;

% Model curve with background
rr = alpha*R + bb;
% Loss derivative subfunctions
fA = 1 - yy./rr;
fB = yy./rr.^2;

if compute_L
    L = sum(rr(ixs) - yy(ixs).*log(rr(ixs)), 'all', 'omitnan');
    yyFactSum = sum(gammaln(yy+1));
    L = L + yyFactSum;
end

% Loss gradient terms
dLda = sum(R(ixs).*fA(ixs), 'omitnan');
dLdb = alpha*sum(dR(1, ixs).*fA(ixs), 'omitnan');
dLdc = alpha*sum(dR(2, ixs).*fA(ixs), 'omitnan');
dLdd = alpha*sum(dR(3, ixs).*fA(ixs), 'omitnan');

grad_L = [dLda; ...
          dLdb; ...
          dLdc; ...
          dLdd];

% Loss Hessian terms
ddLdda = sum(R(ixs).^2.*fB(ixs), 'omitnan');
ddLdadb = sum(dR(1, ixs).*(fA(ixs) + alpha*R(ixs).*fB(ixs)), 'omitnan');
ddLdadc = sum(dR(2, ixs).*(fA(ixs) + alpha*R(ixs).*fB(ixs)), 'omitnan');
ddLdadd = sum(dR(3, ixs).*(fA(ixs) + alpha*R(ixs).*fB(ixs)), 'omitnan');

ddLddb = alpha*(sum( ddR(1, ixs).*fA(ixs) +  alpha*(dR(1, ixs)).^2.*fB(ixs), 'omitnan'));
ddLdbdc = alpha*(sum( ddR(2, ixs).*fA(ixs) +  alpha*dR(1, ixs).*dR(2, ixs).*fB(ixs), 'omitnan'));
ddLdbdd = alpha*(sum( ddR(3, ixs).*fA(ixs) +  alpha*dR(1, ixs).*dR(3, ixs).*fB(ixs), 'omitnan'));

ddLddc = alpha*(sum( ddR(4, ixs).*fA(ixs) +  alpha*(dR(2, ixs)).^2.*fB(ixs), 'omitnan'));
ddLdcdd = alpha*(sum( ddR(5, ixs).*fA(ixs) +  alpha*dR(2, ixs).*dR(3, ixs).*fB(ixs), 'omitnan'));

ddLddd = alpha*(sum( ddR(6, ixs).*fA(ixs) +  alpha*(dR(3, ixs)).^2.*fB(ixs), 'omitnan'));

H_L = [ddLdda   ddLdadb ddLdadc ddLdadd; ...
       ddLdadb  ddLddb  ddLdbdc ddLdbdd; ...
       ddLdadc  ddLdbdc ddLddc  ddLdcdd; ...
       ddLdadd  ddLdbdd ddLdcdd ddLddd];

end