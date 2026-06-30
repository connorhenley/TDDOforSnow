function [R, dR, ddR] = reflectanceDerivates(beta, gamma, delta, tt, ss)
% reflectanceDerivates.m
% Connor Henley
% 4/14/2023
%
% Computes diffusion model output as a function of input parameters.  Model
% is taken from Eq. 5 in Kienle and Patterson's "Improved solutions of the 
% steady-state and the time-resolved diffusion equations for reflectance 
% from a semi-infinite turbid medium" (1997). Also computes first and
% second derivatives of diffusion curve with respect to model parameters.
%
% Parametric model provided in Eq. 13 of text.
%
% Inputs:
%   beta = Exponential decay parameter (beta = mu_a*c)
%   gamma = Rate of gaussian expansion due to scattering (gamma = 2Dc)
%   delta = Square of virtual source depth in medium (delta = z0^2)
%   tt = times of flight for which to evaluate diffusion model.  Times
%       referenced to time light enters turbid medium.
%   ss = Seperation of point at which pulse enters medium and point at
%       which detector observes light exitting medium.
%
% Outputs:
% R = Time-dependent reflectance of medium (model output)
% dR = Gradient of R with respect to model parameters beta, gamma, delta
% ddR = Hessian of R with respect to model parameters beta, gamma, delta

%% Evaluate subfunctions of R = (4/3)*F*G*H

F = @(t, c, d) d*((c*t).^-2.5);
G = @(t, s, b, c, d) exp(-b*t).*exp(-(s.^2 + d)./(2*c*t));
H = @(t, c, d) 1 + (7/3)*exp(-20*d./(9*c*t));

FF = F(tt, gamma, delta);
GG = G(tt, ss, beta, gamma, delta);
HH = H(tt, gamma, delta);

%% Compute subfunction derivative terms

dFdc = -(5/(2*gamma))*FF;
dFdd = FF/delta;
ddFddc = (35/(4*gamma^2))*FF;
ddFdcdd = -(5/(2*gamma*delta))*FF; % Seems to be typically low compared to ddc, but maybe due to diff in scale between gamma and delta
ddFddd = zeros(size(FF));

dGdb = -tt.*GG;
dGdc = ((ss^2 + delta)./(2*gamma^2*tt)).*GG;
dGdd = -(1./(2*gamma*tt)).*GG;

ddGddb = tt.^2.*GG;
ddGdbdc = ((ss^2 + delta)/(2*gamma^2)).*GG;
ddGdbdd = (1/(2*gamma))*GG;
ddGddc = ((ss^2 + delta)./(2*gamma^2*tt)).*(-2/gamma + ((ss^2 + delta)./(2*gamma^2*tt))).*GG;
ddGdcdd = (1./(2*gamma^2*tt)).*(1 - (ss^2 + delta)./(2*gamma*tt) ).*GG;
ddGddd = (1./(4*gamma^2*tt.^2)).*GG;

dHdc = (20*delta./(9*gamma^2*tt)).*(HH-1);
dHdd = -(20*delta./(9*gamma*tt)).*(HH-1);

ddHddc = (40*delta./(9*gamma^3*tt)).*((10*delta./(9*gamma*tt))-1).*(HH-1);
ddHdcdd = (20./(9*gamma^2.*tt)).*(1 - (20*delta./(9*gamma*tt))).*(HH-1);
ddHddd = (400./(81*gamma^2*tt.^2)).*(HH-1);

%% Compute R derivative terms

dRdb = (4/3)*FF.*dGdb.*HH;
dRdc = (4/3)*(dFdc.*GG.*HH + FF.*dGdc.*HH + FF.*GG.*dHdc);
dRdd = (4/3)*(dFdd.*GG.*HH + FF.*dGdd.*HH + FF.*GG.*dHdd);

%grad_R = (4/3)*[dRdb dRdc dRdd]';

ddRddb = (4/3)*FF.*ddGddb.*HH;
ddRdbdc = (4/3)*( dFdc.*dGdb.*HH + FF.*ddGdbdc.*HH + FF.*dGdb.*dHdc );
ddRdbdd = (4/3)*( dFdd.*dGdb.*HH + FF.*ddGdbdd.*HH + FF.*dGdb.*dHdd );

ddRdcdd = (4/3)* ...
    (ddFdcdd.*GG.*HH + FF.*ddGdcdd.*HH + FF.*GG.*ddHdcdd + ...
    dFdc.*dGdd.*HH + dFdc.*GG.*dHdd + ...
    dFdd.*dGdc.*HH + FF.*dGdc.*dHdd + ...
    dFdd.*GG.*dHdc + FF.*dGdd.*dHdc ); 
ddRddc = (4/3)* ...
    (ddFddc.*GG.*HH + FF.*ddGddc.*HH + FF.*GG.*ddHddc + ...
    2*dFdc.*dGdc.*HH + 2*dFdc.*GG.*dHdc + 2*FF.*dGdc.*dHdc); 
ddRddd = (4/3)* ...
    (ddFddd.*GG.*HH + FF.*ddGddd.*HH + FF.*GG.*ddHddd + ...
    2*dFdd.*dGdd.*HH + 2*dFdd.*GG.*dHdd + 2*FF.*dGdd.*dHdd);

%% Prepare outputs

% Model output for alpha = 1
R = (4/3)*FF.*GG.*HH;

% Gradient of R
dR = [dRdb; ...
      dRdc; ...
      dRdd];

% Terms of Hessian of R
ddR = [ddRddb; ddRdbdc; ddRdbdd; ...
               ddRddc;  ddRdcdd; ...
                        ddRddd];
% ddR = [ddRddb;  ... 1
%        ddRdbdc; ... 2
%        ddRdbdd; ... 3
%        ddRddc;  ... 4
%        ddRdcdd; ... 5
%        ddRddd]; % 6

end