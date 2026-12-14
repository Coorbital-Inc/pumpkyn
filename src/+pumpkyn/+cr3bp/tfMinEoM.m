function [yDot,Ht,dHdy,aThrust] = tfMinEoM(tau,y,Tmax,c,muStar,u) %#ok<INUSD>
%% Purpose:
%
%  This routine contains the low-thrust equations of motion in the CR3BP
%  designed to be integrated by a numerical integration routine such as
%  ODE78, ODE113, and ODE45.  This routine will also compute the
%  corresponding state transition matrix along with the states (optional).
%
%  References:
%  2015. AIAA. JGCD. Low-Thrust Minimum-Fuel Optimization in the Circular
%  Restricted Three-Body Problem.
%
%% Inputs:
%
%  tau                      double                  Dimensionless Time
%
%
%  y                        [14 x 1]                Initial States
%                                                   Dimensionless:
%                                                   -------
%                                                   r [x,y,z]
%                                                   v [dr/dt]
%                                                   m [ND]
%                                                   lambda_r [x,y,z]
%                                                   lambda_v [x,y,z]
%                                                   lambda_m 
%
%  Tmax                     double                  Maximum Thrust
%                                                   Magnitude (ND)
%
%  c                        double                  Exhaust Velocity
%                                                   c = Isp*g0 (ND)
%
%  muStar                   double                  Mass Ratio of
%                                                   two primaries
%                                                   muStar = m2/(m1+m2)
%
%  u                        logical                 Optional fixed throttle
%                                                   0 coast, 1 burn. Default
%                                                   uses switching function.
%  Append PHI(:) to y for the full STM or selected columns (14 x K).
%
%% Outputs:
%
%  yDot                     [14 x 1]                Derivative of Initial
%                                                   Dimensionless States
%                                                   With Respect to
%                                                   dimensionless time tau.
%                                                   Append PHIdot(:) for STM.
%  Ht                       double                  Hamiltonian
%  dHdy                     [1 x 14]                Hamiltonian gradient
%  aThrust                  [3 x 1]                 Thrust acceleration (ND)
%
%% Revision History:
%  Darin C. Koblick                                          (c) 10/27/2025
%  Factored gravity / Hamiltonian derivatives                    10/19/2026
%  Copyright Coorbital Inc.
%% ------------------------ Begin Code Sequence ---------------------------
if nargin == 0
   %Table Three: Minimum Time Solutions Computed:
   muStar = 1.21506683E-2;
    lStar = 3.84405000E5;   %characteristic length (km)
    tStar = 3.75676967E5;   %characteristic time (s)
       m0 = 1500;           %Initial Satellite mass (kg)
       g0 = 9.80665*tStar*tStar/(1000*lStar);              %m/s^2 -> ND
     Tmax = 10;                                     %Newtons
     Tmax = (Tmax/m0)*tStar^2/(lStar*1000);         %Max Thrust ND 
     %  tf = 7.8549*86400/tStar;                     %Days ->ND
      Isp = 3000/tStar;    %Specific Impulse s -> ND
        c = Isp*g0;         %Exhuast Velocity (ND)

       %Boundary Conditions:
       r0 = [-0.019488511458668,-0.016033479812051,0];
       v0 = [8.918881923678198,-4.081793688818725,0];

       %Initial States:
       lambda_r0 = [15.616017, 32.875896, -0.094522];
       lambda_v0 = [-0.101606, 0.044791, -0.000150];
       lambda_m0 = 0.133266;
            PHI0 = eye(14);
        y = [r0(:); v0(:); 1; lambda_r0(:); lambda_v0(:); lambda_m0; PHI0(:)];
     [yDot,Ht,dHdy,aThrust] = pumpkyn.cr3bp.tfMinEoM(0,y,Tmax,c,muStar);
        return;
end

%Extract initial states:
       r = y(1:3);
       v = y(4:6);
       m = y(7);
lambda_r = y(8:10);
lambda_v = y(11:13);
       p = norm(lambda_v);

%Definition of g(r), h(v) and their partial derivatives G and H (Eq. 2, 8):
       I = eye(3);
       H = [0 2 0; -2 0 0; 0 0 0];
       G = diag([1 1 0]);
       g = G*r;
if numel(y) > 14
    A = zeros(14);
end
mass = [1-muStar,muStar];
for k = 1:2
    d = r;
    d(1) = d(1) + muStar - (k-1);
    d2 = d'*d;
    w = mass(k)/d2^1.5;
    g = g - w*d;
    G = G + w*(3*(d*d')/d2 - I);
    if numel(y) > 14
        % Derivative of -G'*lambda_v with respect to position.
        b = d'*lambda_v;
        B = b*I + d*lambda_v' + lambda_v*d' - (5*b/d2)*(d*d');
        A(8:10,1:3) = A(8:10,1:3) - (3*w/d2)*B;
    end
end

%Determine the minimum-time switching function (Equation 19):
if nargin < 6
    u = c*p/m + y(14) >= 0;
end

%Thrust direction (Equation 10) and state derivatives (Equation 15):
    alpha = -lambda_v/max(p,eps);
  aThrust = (u*Tmax/m)*alpha;
     vDot = g + H*v + aThrust;
     mDot = -u*Tmax/c;
    lmDot = -p*u*Tmax/m^2;

%Costate derivatives and Hamiltonian for minimum time (Equation 17):
     yDot = [v; vDot; mDot; -G'*lambda_v; -lambda_r-H'*lambda_v; lmDot];
if nargout > 1
    Ht = 1 + lambda_r'*v + lambda_v'*vDot + y(14)*mDot;
end
if nargout > 2
    %Compute dHdy = [dH/dr, dH/dv, dH/dm, dH/dLambda_r, dH/dLambda_v, dH/dLambda_m]
    dHdy = [lambda_v'*G, lambda_r'+lambda_v'*H, -lmDot, v', vDot', mDot];
end

%Compute the derivative of the state transition matrix (STM):
% A = d(yDot)/dy on a single burn or coast arc, PHIdot = A*PHI.
if numel(y) > 14
    A(1:3,4:6)     = I;
    A(4:6,1:3)     = G;
    A(4:6,4:6)     = H;
    A(4:6,7)       = -aThrust/m;
    A(4:6,11:13)   = -(u*Tmax/(m*max(p,eps)))*(I-alpha*alpha');
    A(8:10,11:13)  = -G';
    A(11:13,8:10)  = -I;
    A(11:13,11:13) = -H';
    A(14,7)        = -2*lmDot/m;
    A(14,11:13)    = aThrust'/m;
    phiDot = A*reshape(y(15:end),14,[]);
    yDot = [yDot; phiDot(:)];
end
end


