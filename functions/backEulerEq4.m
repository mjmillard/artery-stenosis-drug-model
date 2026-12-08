function sol = backEulerEq4(h,k,r1,R,r_vals,K,m,C,Beta)
    % Backward Euler in z for U_f G_z = K (1/r)(r G_r)_r with the no-flux
    % (Neumann) BC at r1. Same discretization and arguments as bdf2Eq4;
    % used only for the BE/BDF2 cost comparison in benchmark_timing.m.
    delta_z = 2/k;
    delta_r = (R - r1)/h;
    lambda_0 = K*delta_z/(delta_r^2);

    sol = zeros(h+1,k+1);
    sol(:,1) = 0.5;

    for i = 2:k+1
        % max(0,.) guards the spline overshooting R = 1 by ~1e-5
        steps_plaque = max(0, floor((1-r_vals(i))/delta_r));
        mat_size = h-steps_plaque;

        r_cords = (r1:delta_r:1-(1+steps_plaque)*(delta_r))';
        lambda_1 = (K*delta_z)/(delta_r^2) * (r_cords+0.5*delta_r)./(r_cords);
        lambda_2 = (K*delta_z)/(delta_r^2) * (r_cords-0.5*delta_r)./(r_cords);
        U_f = computeVelocity(r1,(R-delta_r*steps_plaque),m,C,r_cords,Beta);
        main_diag = U_f + 2*lambda_0;

        lambda_1(1) = 2*lambda_0;
        lambda_1 = [0; lambda_1(1:end-1)];
        lambda_2 = [lambda_2(2:end); 0];

        A = spdiags([-lambda_2 main_diag -lambda_1],[-1 0 1],mat_size,mat_size);
        sol(1:mat_size,i) = A\(U_f.*sol(1:mat_size,i-1));
    end
end
