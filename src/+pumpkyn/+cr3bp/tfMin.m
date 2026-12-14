function [sol_lambda0_tf,converged] = tfMin(rv0,rvf,lambda0_tf,Tmax,c,muStar,solverType)
%% Purpose:
%
%  Solve a single-arc minimum-time CR3BP transfer between two fixed
%  rotating-frame states. Free final mass implies lambda_m(tf) = 0 and
%  lambda_m(t) >= 0, so the optimal throttle is one. Solve for the flight
%  time and direction of [lambda_r;lambda_v] (six unknowns)
%  with an analytic STM, then recover lambda_m(0) and the scale from H = 0.
%
%% Inputs:
%
%  rv0, rvf                 [1 x 6]                 Initial/final [r,v] (ND)
%  lambda0_tf               [8 x 1]                 Initial guess (ND)
%                                                   [lambda_r;lambda_v;
%                                                    lambda_m;tf]. Entry 7
%                                                   is recomputed.
%  Tmax                     scalar or vector        Thrust (ND), m0 = 1.
%                                                   For continuation, start
%                                                   at the seed thrust and
%                                                   end at the desired thrust.
%  c                        double                  Exhaust velocity (ND)
%  muStar                   double                  m2/(m1+m2)
%  solverType               string                  'fsolve' (default) or
%                                                   'lsqnonlin'
%
%% Outputs:
%
%  sol_lambda0_tf           [8 x 1]                 [lambda_r;lambda_v;
%                                                    lambda_m;tf] (ND)
%                                                   at the last thrust tried.
%                                                   If unsolved, return the
%                                                   last tested direction and
%                                                   time with lambda_m(0)
%                                                   recovered from that arc.
%  converged                logical                 All terminal conditions
%                                                   met at requested thrust.
%
%  Example: x = pumpkyn.cr3bp.tfMin(rv0,rvf,x0,linspace(T0,Tf,21),c,muStar);
%
%% Revision History:
%  Darin C. Koblick                                          (c) 10/29/2025
%  Copyright Coorbital Inc.
%% ------------------------ Begin Code Sequence ---------------------------

if nargin == 0
   %Table Three: Minimum Time Solutions Computed:
   muStar = 1.21506683E-2;
    lStar = 3.84405000E5;                           %characteristic length (km)
    tStar = 3.75676967E5;                           %characteristic time (s)
       m0 = 1500;
       g0 = 9.80665 * tStar^2/(1000*lStar);         %m/s^2 -> ND
     Tmax = 0.8;                                    %Newtons
     Tmax = (Tmax/m0)*tStar^2/(lStar*1000);         %Max Thrust ND 
      Isp = 3000/tStar;    %Specific Impulse s -> ND
        c = Isp*g0;         %Exhuast Velocity (ND)
       %Boundary Conditions:
       rv0 = [-0.019488511458668,-0.016033479812051,0, ...
               8.918881923678198,-4.081793688818725,0];

       rvf = [0.823385182067467,0,-0.022277556273235, ...
              0,                0.134184170262437,0];

    %Initial States for Tmax = 0.8N:
       lambda0_tf = [ -78.2696859634265
         -380.485644187065
          5.76026987520663
          1.05579750843103
         -0.78118612362464
      -0.00743727273612572
          20.2103357875488
          15.3190846824972];

 [sol_lambda0_tf,converged] = pumpkyn.cr3bp.tfMin(rv0,rvf, ...
                   lambda0_tf,Tmax,c,muStar,'fsolve');
   %Take the solution and re-compute the trajectory: 
       [tau,rv] = pumpkyn.cr3bp.tfMinProp(sol_lambda0_tf(8), ...
                  [rv0,1,sol_lambda0_tf(1:7)'],Tmax,c,muStar);

     %Show the 3D trajectory:
      hIn = figure('color',[0 0 0]);
     pumpkyn.cr3bp.showEarth([],lStar,muStar,hIn); hold on;
     pumpkyn.cr3bp.showMoon(lStar,muStar,hIn);
     plot3(rv(:,1),rv(:,2),rv(:,3),'w'); hold on;
     plot3(rv0(:,1),rv0(:,2),rv0(:,3),'.g','markersize',15);
     plot3(rvf(:,1),rvf(:,2),rvf(:,3),'.r','markersize',15);
     axis equal;
     grid on; set(gca,'Clipping','off');

     %Show the mass and delta-V:
     figure('Color',[1 1 1]);
     subplot(1,2,1);
     m = rv(:,7);
     plot(tau.*tStar./86400,m.*m0);
     grid on;
     xlabel('Time [Days]'); ylabel('Mass [kg]');
     subplot(1,2,2);
     dV = c.*log(1./m);
     plot(tau.*tStar./86400,dV.*lStar./tStar);
     grid on;
     xlabel('Time [Days]'); ylabel('\DeltaV [km/s]');

     return;
end

if nargin < 7 || isempty(solverType), solverType = 'fsolve'; end
opts = optimoptions(solverType,'Display','iter','SpecifyObjectiveGradient',true, ...
    'FunctionTolerance',1e-14,'StepTolerance',1e-12,'OptimalityTolerance',1e-7, ...
    'MaxIterations',50,'ScaleProblem','jacobian');

%% Fix the largest costate to remove the arbitrary positive scale:
converged = false;
    x = lambda0_tf(:);
   tf = x(8);
  lam = x(1:6);
[~,k] = max(abs(lam));
  idx = setdiff(1:6,k);
 PHI0 = eye(14);
 PHI0 = PHI0(:,[idx+7 7]);    %Five free costates and initial mass

%% Single-arc shooting with optional thrust continuation:
for i = 1:numel(Tmax)
    T = Tmax(i);
    if i > 1
        %Predict the new costates and time from the previous STM.
        %Increasing T is equivalent to decreasing the initial mass.
        step = (J(1:6,1:6)\J(1:6,7))*log(T/Tmax(i-1));
        lam(idx) = lam(idx) + step(1:5);
        tf = tf + step(6);
    end

    %Use the log of propellant mass / final mass to keep 0 < tf < c/T.
    f = min(max(tf*T/c,eps),1-eps);
    z = [lam(idx); log(f/(1-f))];
    %Constrain m0 = 1 so the returned Jacobian includes dR/dm0.
    if i < numel(Tmax), z(7) = 1; end
    if strcmpi(solverType,'fsolve')
        [z,R,flag,~,J] = fsolve(@shootingResidual,z,opts);
    else
        [z,~,R,flag,~,~,J] = lsqnonlin(@shootingResidual,z,[],[],opts);
    end
    fprintf('Tmax = %.8g ND, exitflag = %d, max residual = %.3g ND\n',T,flag,norm(R,inf));
    if norm(R,inf) > 1e-8, return; end
    lam(idx) = z(1:5);
    tf = (c/T)/(1+exp(-z(6)));
    if i < numel(Tmax)
        J(:,6) = J(:,6)/(tf*(1-tf*T/c));
    end
end

%% Recover lambda_m(0) from lambda_m(tf) = 0, then scale for H(tf) = 0:
[~,Y,Hf] = pumpkyn.cr3bp.tfMinProp(tf,[rv0(:);1;lam;0],T,c,muStar,true);
      lm = -Y(end,14);
   scale = 1-Hf+lm*T/c;
if scale <= 0, return; end
  lambda = [lam;lm]/scale;

%Verify all eight terminal conditions on one continuous propagation:
  [t,Y,Hf] = pumpkyn.cr3bp.tfMinProp(tf,[rv0(:);1;lambda],T,c,muStar);
         R = [Y(end,1:6)'-rvf(:);Y(end,14);Hf];
 converged = t(end) == tf && norm(R,inf) < 1e-8;
if converged, sol_lambda0_tf = [lambda;tf]; end

    function [res,jac] = shootingResidual(trial)
    %----------------------------------------------------------------------
    %  SHOOTINGRESIDUAL  Analytic residual and Jacobian for indirect CR3BP
    %
    %  Inputs:
    %       trial    Five free costates, log of propellant / final mass
    %                and initial mass for thrust continuation
    %       lam,idx  Initial costates and indices of free components
    %       rv0,rvf  Initial and final position/velocity (ND)
    %       T,c      Maximum thrust and exhaust velocity (ND)
    %       muStar   Mass ratio of primary bodies
    %
    %  Outputs:
    %       res      Terminal position/velocity residuals
    %       jac      Analytic Jacobian from the propagated STM
    %----------------------------------------------------------------------
        %Initial augmented state and STM:
          m0 = 1;
        if numel(trial) == 7, m0 = trial(7); end
          l0 = lam;
     l0(idx) = trial(1:5);
         tof = (c/T)/(1+exp(-trial(6)));
          y0 = [rv0(:);m0;l0;0;PHI0(:)];

        %Integrate the equations of motion and extract the final state:
        [tau,states] = pumpkyn.cr3bp.tfMinProp(tof,y0,T,c,muStar,true);
           yf = states(end,1:14)';
          res = yf(1:6)-rvf(:);
        if tau(end) < tof, res(:) = 1e6; end

        %Return the last trial even when the solver rejects its final step:
        sol_lambda0_tf = [l0;-yf(14);tof];

        %Analytic Jacobian wrt the free costates and transformed final time:
        PHI = reshape(states(end,15:end),14,6);
         Ff = pumpkyn.cr3bp.tfMinEoM(tof,yf,T,c,muStar,true);
        jac = [PHI(1:6,1:5), Ff(1:6)*(tof*(1-tof*T/c))];
        if numel(trial) == 7
            res = [res;m0-1];
            jac = [jac,PHI(1:6,6);zeros(1,6),1];
        end
    end
end
