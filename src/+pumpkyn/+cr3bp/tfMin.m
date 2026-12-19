function [sol_lambda0_tf,converged] = tfMin(rv0,rvf,lambda0_tf,Tmax,c,muStar,solverType)
%% Purpose:
%
%  Solve a single-arc minimum-time CR3BP transfer between two fixed
%  rotating-frame states. Free final mass implies lambda_m(tf) = 0 and
%  lambda_m(t) >= 0, so the optimal throttle is one. Solve for the flight
%  time and direction of [lambda_r;lambda_v] (six unknowns)
%  with an analytic STM, then recover lambda_m(0) and the scale from H = 0.
%  Use adaptive pseudo-arclength continuation between thrust waypoints.
%  If shooting stalls, try up to three batches of random costate directions
%  at the requested thrust. Continue the closest endpoint to rvf (eta = 1).
%  Set rng before calling to repeat the same search.
%  The heartbeat tracks accepted thrusts (ND). Gap is relative to the
%  current goal. Since best counts accepted steps without a closer thrust.
%
%% Inputs:
%
%  rv0, rvf                 [1 x 6]                 Initial/final [r,v] (ND)
%  lambda0_tf               [8 x 1]                 Initial guess (ND)
%                                                   [lambda_r;lambda_v;
%                                                    lambda_m;tf]. Entry 7
%                                                   is recomputed after shooting.
%  Tmax                     scalar or vector        Thrust (ND), m0 = 1.
%                                                   Scalar auto-detects a verified
%                                                   seed. Vector specifies thrust
%                                                   waypoints in order.
%  c                        double                  Exhaust velocity (ND)
%  muStar                   double                  m2/(m1+m2)
%  solverType               string                  'fsolve' or
%                                                   'lsqnonlin'
%                                                   'both' (default) tries lsqnonlin then
%                                                   fsolve. Prefer fewer iterations
%                                                   and switch on a tie. Compare
%                                                   again on rejection or after
%                                                   more than 7 iterations.
%
%% Outputs:
%
%  sol_lambda0_tf           [8 x 1]                 [lambda_r;lambda_v;
%                                                    lambda_m;tf] (ND)
%                                                   at the last thrust tried.
%                                                   If unsolved, return the
%                                                   best target-state fit and
%                                                   time with lambda_m(0)
%                                                   recovered from that arc.
%  converged                logical                 All terminal conditions
%                                                   met at requested thrust.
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
                   lambda0_tf,Tmax,c,muStar,'both');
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

if nargin < 7 || isempty(solverType), solverType = 'both'; end
solvers = lower(string(solverType));
compare = solvers == "both";
if compare, solvers = ["lsqnonlin","fsolve"]; end
maxIter = 100;

%% Recover the thrust of a previous solution from H(0) = 0:
x = lambda0_tf(:);
verified = false;
if isscalar(Tmax)
    %Check if the initial guess already satisfies the BVP:
    if verifyArc(x,Tmax)
        sol_lambda0_tf = x;
        converged = true;
        return;
    end

    [~,H0] = pumpkyn.cr3bp.tfMinEoM(0,[rv0(:);1;x(1:7)],0,c,muStar,true);
    Tseed = H0/(norm(x(4:6))+x(7)/c);
    %Only continue from a verified solution. Otherwise shoot at Tmax.
    if Tseed > 0 && Tseed*x(8) < c && abs(Tseed-Tmax) > 1e-8*Tmax ...
            && verifyArc(x,Tseed)
        Tmax = [Tseed Tmax];
        verified = true;
    end
end

%% Single-arc shooting with adaptive thrust continuation:
offset = [];
w = []; u = []; target = []; p = [];  %Current point, step and continuation parameter
sol_lambda0_tf = x;
for i = 1:numel(Tmax)
    goal = Tmax(i);
    bestResnorm = inf;
    bestSeed = sol_lambda0_tf;
    x = sol_lambda0_tf;
    if i > 1
        [sol_lambda0_tf,converged] = follow(x,Tmax(i-1));
    elseif verified
        continue;
    else
        [sol_lambda0_tf,converged] = correct(x,goal,[],0);
    end
    if ~converged, [sol_lambda0_tf,converged] = restart(x); end
    if ~converged
        sol_lambda0_tf = bestSeed;
        fprintf('STOP   Could not verify T = %.10g ND.\n',goal);
        return;
    elseif isscalar(Tmax)
        fprintf('REACHED   T = %.10g ND   %s\n',goal,solvers(1));
    end
end

    function [sol,ok] = restart(seed)
        %Vary the direction and use the time of closest approach at fixed thrust.
        %Move rvf + (1-eta)*offset to rvf as eta goes from zero to one.
        n = seed(1:6)/norm(seed(1:6));
        %Pair the perturbations so lambda_r'*v + lambda_v'*a changes little.
        rate = pumpkyn.cr3bp.tfMinEoM(0,[rv0(:);1;n;0],goal,c,muStar,true);
        v = rate(1:3); a = rate(4:6);
        shift = [v/max(norm(v),eps);-a*norm(v)/max(a'*a,eps)];
        if ~any(shift), shift = randn(6,1); end
        tf = seed(8);
        if i > 1, tf = tf*Tmax(i-1)/goal; end
        center = [0;0];
        for trial = 1:3
            %Refine around the closest pass from the last batch.
            fprintf('\nRESTART %d/3   T %.10g ND   Screening 64 directions\n',trial,goal);
            miss = inf;
            for j = 1:64
                delta = center + (rand(2,1)-0.5).*[0.4;0.02]/4^(trial-1);
                dir = n + delta(1)*shift;
                dir(4:6) = dir(4:6)*(1+delta(2));
                dir = dir/norm(dir);
                [t,Y] = pumpkyn.cr3bp.tfMinProp(min(1.1*tf,0.95*c/goal), ...
                    [rv0(:);1;dir;0],goal,c,muStar,true);
                [dist,k] = min(vecnorm(Y(2:end,1:6)-rvf(:)',2,2));
                if dist < miss
                    miss = dist;
                    best = delta;
                    start = [dir;0;t(k+1)];
                    offset = Y(k+1,1:6)'-rvf(:);
                end
            end
            center = best;
            fprintf('   Initial endpoint miss %.3g ND\n',miss);
            [sol,ok] = follow(start,goal);
            if ok, break; end
        end
        offset = [];
    end

    function [sol,ok] = follow(sol,T)
        %Retry failed steps from the last accepted solution.
        maxIter = 10;   %Shrink the thrust step if correction stalls
        boundary = ~isempty(offset);
        if boundary
            p = 0; target = 1;
        else
            p = log(T); target = log(goal);
            fprintf('\ntfMin   Start %.10g ND   Goal %.10g ND\n',T,goal);
        end

        %Trace [unit costate; log(propellant/final mass); log(thrust) or eta].
        h = 0.05;
        du = 0;
        prevSlope = [zeros(7,1);sign(target-p)];
        best = p;
        stalled = 0;
        count = 0;
        ok = p == target;
        while ~ok
            tf = sol(8);
            n = sol(1:6)/norm(sol(1:6));
            f = T*tf/c;
            w = [n;log(f/(1-f));p];

            %Predict the new costates and time from the previous STM.
            %Increasing T is equivalent to decreasing the initial mass.
            [~,k] = max(abs(n));
            idx = setdiff(1:6,k);
            PHI0 = eye(14);
            PHI0 = PHI0(:,[idx+7 7]);    %Five free costates and initial mass
            [~,Y] = pumpkyn.cr3bp.tfMinProp(tf,[rv0(:);1;n;0;PHI0(:)],T,c,muStar,true);
            PHI = reshape(Y(end,15:end),14,6);
            Ff = pumpkyn.cr3bp.tfMinEoM(tf,Y(end,1:14)',T,c,muStar,true);
            %Scale the predictor columns, then recover the physical step.
            J = [PHI(1:6,1:5),Ff(1:6)*tf*(1-f),-PHI(1:6,6)-Ff(1:6)*tf];
            if boundary, J(:,7) = offset; end
            D = diag(1./max(vecnorm(J),eps));
            step = D*null(J*D);
            dn = zeros(6,1);
            dn(idx) = step(1:5);
            %Follow the same tangent direction even when thrust reverses.
            dw = [dn-n*(n'*dn);step(6:7)];
            dw = dw/norm(dw);
            if dw'*prevSlope < 0, dw = -dw; end

            while true
                %Shoot at the exact waypoint when it is within one tangent step.
                u = h;
                gap = target-p;
                if ~boundary, gap = log(goal/T); end
                finish = sign(gap)*h*dw(8) >= abs(gap);
                if finish, u = gap/dw(8); end
                guess = w + u*dw;
                %Use both endpoint slopes when two solutions are available.
                if du ~= 0 && u < 2*du
                    guess = spline([-1 0],[du*prevSlope prev w du*dw],u/du);
                end
                plane = dw;
                if finish, guess(8) = target; plane = []; end
                Tnew = goal;
                if ~boundary && ~finish, Tnew = exp(guess(8)); end
                seed = [guess(1:6);0;(c/Tnew)/(1+exp(-guess(7)))];
                [sol,pass,iter,Tnew,next,err] = correct(seed,Tnew,plane,guess(8));
                if pass, break; end
                h = h/4;
                if h < 1e-8 || (boundary && h < 1e-4), return; end
                if boundary
                    fprintf('  RETRY   Holding endpoint %.3f%%   Next step %.2g\n',100*p,h);
                else
                    fprintf('  RETRY   Rejected %.10g ND   Holding %.10g ND   Next step %.2g\n',Tnew,T,h);
                end
            end
            prev = w;
            prevSlope = dw;
            du = norm(next-w);
            trend = 'TOWARD';
            if abs(next(8)-target) > abs(p-target), trend = 'AWAY'; end
            if next(8) == p, trend = 'STEADY'; end
            if finish, trend = 'REACHED'; end
            T = Tnew;
            p = next(8);
            if ~boundary, p = log(T); end
            ok = finish;
            %Recover the step quickly after an easy correction.
            if iter <= 3 && err < 0.08
                h = min(1.9*h,0.15);
            elseif iter <= 4 && err < 0.12
                h = min(1.5*h,0.15);
            elseif iter > 7 || err > 0.25
                h = 0.6*h;
            end

            %Stop after 100 steps without getting closer to the waypoint.
            stalled = stalled + 1;
            if abs(target-p) < abs(target-best), best = p; stalled = 0; end
            count = count + 1;
            if boundary
                fprintf('%4d %-7s   %-10s Endpoint %.3f%%   Best %.3f%%\n', ...
                    count,trend,solvers(1),100*p,100*best);
                if count >= 24 || stalled >= 4 || (count >= 3 && best < 0.04), return; end
            else
                fprintf(['%4d %-7s   %-10s T %.10g   Goal %.10g   Gap %.4g%%   ' ...
                         'Best %.10g   Since best %d/100\n'], ...
                         count,trend,solvers(1),T,goal,100*abs(T-goal)/goal,exp(best),stalled);
                if stalled >= 100
                    fprintf('STOP   No closer thrust in 100 accepted steps.\n');
                    return;
                end
            end
        end
    end

    function ok = verifyArc(state,thrust)
        %Verify all eight terminal conditions on one continuous propagation:
        [t,Y,Hf] = pumpkyn.cr3bp.tfMinProp(state(8),[rv0(:);1;state(1:7)],thrust,c,muStar);
        R = [Y(end,1:6)'-rvf(:);Y(end,14);Hf];
        ok = t(end) == state(8) && norm(R,inf) < 1e-8;
    end

    function [sol,ok,iter,thrust,next,err] = correct(seed,initial,tangent,param)
        %Compare from the same guess. Keep the accepted step with fewer iterations.
        ok = false;
        for method = solvers
            [v,pass,it,burn,q] = shoot(seed,initial,tangent,method,param);
            point = [];
            e = 0;
            if pass
                frac = burn*v(8)/c;
                point = [v(1:6)/norm(v(1:6));log(frac/(1-frac));q];
                if ~isempty(tangent)
                    e = norm(point-w-u*tangent)/u;
                    pass = e < 0.4 && (p-target)*(q-target) > 0;
                end
            end
            if ~ok || (pass && it <= iter)
                sol = v; ok = pass; iter = it; thrust = burn;
                next = point; err = e;
                if method ~= solvers(1), solvers = fliplr(solvers); end
            end
            if ~compare && ok && iter <= 7, break; end
        end
        compare = false;
    end

    function [sol,ok,iter,thrust,q] = shoot(seed,thrust,tangent,method,q)
        %Fix the largest costate at each thrust to remove the arbitrary scale:
        lam = seed(1:6);
        [~,fixed] = max(abs(lam));
        free = setdiff(1:6,fixed);
        basis = eye(14);
        arcStep = ~isempty(tangent);
        cols = free+7;
        varyThrust = arcStep && isempty(offset);
        if varyThrust, cols(6) = 7; end
        basis = basis(:,cols);

        %Use the log of propellant mass / final mass to keep 0 < tf < c/T.
        f = min(max(seed(8)*thrust/c,eps),1-eps);
        z0 = [lam(free);log(f/(1-f))];
        if arcStep
            z0(7) = q;
            center = [lam/norm(lam);z0(6:7)];
        end
        S = eye(numel(z0));   %Solve for scaled increments about z0.
        opts = optimoptions(method,'Display','Iter','SpecifyObjectiveGradient',true, ...
            'FunctionTolerance',1e-14,'StepTolerance',1e-12,'OptimalityTolerance',1e-12, ...
            'MaxIterations',maxIter);
        if method == "fsolve"
            [dz,R,~,out] = fsolve(@shootingResidual,zeros(size(z0)),opts);
        else
            [dz,~,R,~,out] = lsqnonlin(@shootingResidual,zeros(size(z0)),[],[],opts);
        end
        iter = out.iterations;
        z = z0 + S*dz;
        if arcStep, q = z(7); end
        if varyThrust, thrust = exp(q); end
        ok = false;
        if ~(norm(R,inf) <= 1e-8), return; end
        lam(free) = z(1:5);
        tof = (c/thrust)/(1+exp(-z(6)));
        if arcStep && ~varyThrust
            %Intermediate endpoints only need the costate direction and time.
            sol = [lam;sol(7);tof];
            ok = true;
            return;
        end

        %Recover lambda_m(0) from lambda_m(tf) = 0, then scale for H(tf) = 0:
        [~,states,H] = pumpkyn.cr3bp.tfMinProp(tof,[rv0(:);1;lam;0],thrust,c,muStar,true);
        lm = -states(end,14);
        scale = 1-H+lm*thrust/c;
        if scale <= 0, return; end
        candidate = [[lam;lm]/scale;tof];
        ok = verifyArc(candidate,thrust);
        if ok, sol = candidate; end

        function [res,jac] = shootingResidual(delta)
        %----------------------------------------------------------------------
        %  SHOOTINGRESIDUAL  Analytic residual and Jacobian for indirect CR3BP
        %
        %  Inputs:
        %       delta    Scaled step from the initial guess
        %       trial    Five free costates, log of propellant / final mass
        %                with log thrust or eta appended for pseudo-arclength steps
        %       lam,free Initial costates and indices of free components
        %       rv0,rvf  Initial and final position/velocity (ND)
        %       thrust,c Maximum thrust and exhaust velocity (ND)
        %       tangent  Unit tangent, empty for a fixed thrust
        %       muStar   Mass ratio of primary bodies
        %
        %  Outputs:
        %       res      Terminal position/velocity residuals
        %                and the tangent plane constraint during continuation
        %       jac      Analytic Jacobian from the propagated STM
        %----------------------------------------------------------------------
            %Initial augmented state and STM:
            trial = z0 + S*delta;
            l0 = lam;
            l0(free) = trial(1:5);
            burn = thrust;
            if varyThrust, burn = exp(trial(7)); end
            time = (c/burn)/(1+exp(-trial(6)));
            y0 = [rv0(:);1;l0;0;basis(:)];

            %Integrate the equations of motion and extract the final state:
            [tau,arc] = pumpkyn.cr3bp.tfMinProp(time,y0,burn,c,muStar,true);
            yf = arc(end,1:14)';
            res = yf(1:6)-rvf(:);
            if tau(end) < time, res(:) = 1e6; end

            sol = [l0;-yf(14);time];
            %Compare all attempts against the real endpoint before continuation offsets.
            resnorm = res'*res;
            if burn == goal && tau(end) == time && resnorm < bestResnorm
                bestResnorm = resnorm;
                bestSeed = sol;
            end

            %Analytic Jacobian wrt the free costates and transformed final time:
            stm = reshape(arc(end,15:end),14,[]);
            rate = pumpkyn.cr3bp.tfMinEoM(time,yf,burn,c,muStar,true);
            jac = [stm(1:6,1:5),rate(1:6)*(time*(1-time*burn/c))];
            if arcStep
                %Correct in the plane normal to the tangent at the predictor.
                dir = l0/norm(l0);
                res(7) = tangent'*([dir;trial(6:7)]-center);
                a = tangent(1:6);
                a = (a-dir*(dir'*a))/norm(l0);
                if varyThrust
                    jac(:,7) = -stm(1:6,6)-rate(1:6)*time;
                else
                    res(1:6) = res(1:6)-(1-trial(7))*offset;
                    jac(:,7) = offset;
                end
                jac(7,:) = [a(free);tangent(7:8)]';
            end
            %Fix the initial column norms at 0.1 for the trust-region step.
            if ~any(delta), S = diag(0.1./max(vecnorm(jac),eps)); end
            jac = jac*S;
        end
    end
end
