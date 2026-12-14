function [tau,y,Hf,dHdy] = tfMinProp(tf,y0,Tmax,c,muStar,fullBurn)
%% Purpose:
%
%  Propagate the CR3BP states, costates and optional STM. Stop at each
%  thrust switch and correct the STM for the change in switching time.
%
%% Inputs:
%
%  tf                       double                  Dimensionless Time
%                                                   corresponding to time
%                                                   of flight
%
%  y0                        [14 x 1]               Initial States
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
%  fullBurn                 logical                 Force full thrust for
%                                                   tfMin (default false)
%
%  Append PHI(:) to y0 for the full STM or selected columns (14 x K).
%  The propagated columns are returned in y(:,15:end).
%
%% Outputs:
%
%  tau                      [N  x 1]                Dimensionless Time
%
%  y                        [N x 14]                Pos/Vel/m/CoStates
%                                                   Dimensionless:
%                                                   -------
%                                                   r [x,y,z]
%                                                   v [dr/dt]
%                                                   m [ND]
%                                                   lambda_r [x,y,z]
%                                                   lambda_v [x,y,z]
%                                                   lambda_m 
%
% Hf                        double                  Hamiltonian at tf
%
%
% dHdy                      [1 x 14]                partial derivative
%                                                   of Hf wrt states
%
%% Revision History:
%  Darin C. Koblick                                          (c) 10/27/2025
%  Copyright Coorbital Inc.
%% ------------------------ Begin Code Sequence ---------------------------
if nargin == 0
   %Table Three: Minimum Time Solutions Computed:
   muStar = 1.21506683E-2;
    lStar = 3.84405000E5;   %characteristic length (km)
    tStar = 3.75676967E5;   %characteristic time (s)
       m0 = 1500;           %Initial Satellite mass (kg)
       g0 = 9.80665*tStar*tStar/(1000*lStar);       %m/s^2 -> ND
     Tmax = 10;                                     %Newtons
     Tmax = (Tmax/m0)*tStar^2/(lStar*1000);         %Max Thrust ND 
      Isp = 3000/tStar;    %Specific Impulse s -> ND
        c = Isp*g0;         %Exhuast Velocity (ND)

       %Boundary Conditions:
       r0 = [-0.019488511458668,-0.016033479812051,0];
       v0 = [8.918881923678198,-4.081793688818725,0];

       %Initial States:
       lambda_r0 = [15.616017, 32.875896, -0.094522];
       lambda_v0 = [-0.101606, 0.044791, -0.000150];
       lambda_m0 = 0.133266;
              tf = 8.6*86400/tStar;
              y0 = [r0(:); v0(:); m0/m0; lambda_r0(:); lambda_v0(:); lambda_m0];
 [tau,y,Hf,dHdy] = pumpkyn.cr3bp.tfMinProp(tf,y0,Tmax,c,muStar);

     figure('Color',[1 1 1]);
     plot3(y(:,1),y(:,2),y(:,3));
     axis equal;
     grid on;
     return;
end

if nargin < 6, fullBurn = false; end

%% Propagate each burn or coast arc to the next switch or final time:
opts = odeset('RelTol',1e-13,'AbsTol',1e-15,'Refine',1);
if ~fullBurn
    opts = odeset(opts,'Events',@eventFunc);
end
   u = fullBurn || c*norm(y0(11:13))/y0(7) + y0(14) >= 0;
 tau = 0;
   y = y0(:)';
while true
    [t,Y,te] = ode89(@pumpkyn.cr3bp.tfMinEoM,[tau(end) tf],y(end,:)',opts,Tmax,c,muStar,u);
    tau = [tau; t(2:end)]; %#ok<AGROW>
      y = [y; Y(2:end,:)]; %#ok<AGROW>
    if fullBurn || isempty(te) || te(end) ~= t(end) || t(end) == tf || t(end) == t(1)
        break;
    end

    %Correct the STM for the change in switching time (saltation matrix):
    % n = dS/dy, f1 and f2 are the state derivatives before and after the switch.
    if numel(y0) > 14
          q = y(end,1:14)';
          p = norm(q(11:13));
          n = zeros(1,14);
        n([7 11:14]) = [-c*p/q(7)^2, c*q(11:13)'/(q(7)*p), 1];
         f1 = pumpkyn.cr3bp.tfMinEoM(t(end),q,Tmax,c,muStar,u);
         f2 = pumpkyn.cr3bp.tfMinEoM(t(end),q,Tmax,c,muStar,~u);
        PHI = reshape(y(end,15:end),14,[]);
        PHI = PHI + (f2-f1)*(n*PHI)/(n*f1);
        y(end,15:end) = PHI(:)';
    end
    u = ~u;
end

%% Re-compute the final Hamiltonian and its partial derivatives:
if nargout > 2
    [~,Hf,dHdy] = pumpkyn.cr3bp.tfMinEoM(tau(end),y(end,1:14)',Tmax,c,muStar,u);
end
end

function [value,isterminal,direction] = eventFunc(~,y,~,c,~,u)
%----------------------------------------------------------------------
%  EVENTFUNC  Stop integration when the minimum-time throttle changes.
%  Detect only the next crossing to avoid triggering again on restart.
%----------------------------------------------------------------------
       value = c*norm(y(11:13))/y(7) + y(14);
  isterminal = 1;
   direction = 1-2*u;     % Burn to coast (-1), coast to burn (+1)
end

