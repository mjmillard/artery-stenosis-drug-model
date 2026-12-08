function sol = bdf2Eq4(h,k,r1,R,r_vals,K,m,C,Beta,bc)
    % BDF2 in z for U_f G_z = K (1/r)(r G_r)_r, from blood_flow_finale.mlx.
    % r_vals is the vessel radius R(z) on the z grid (see setup_geometry.m);
    % G = 0 at the arterial wall and G = 0.5 at the inlet. bc sets the
    % condition at r1: 'neumann' (no-flux, default) or 'dirichlet' (G = 0).
    if nargin < 10
        bc = 'neumann';
    end
    dirichlet = strcmpi(bc, 'dirichlet');

    delta_z = 2/k;
    delta_r = (R - r1)/h;

    r_cords = (r1:delta_r:1-delta_r)';
    lambda_0 = K*delta_z/(delta_r^2);
    lambda_1 = (K*delta_z)/(delta_r^2) * (r_cords+0.5*delta_r)./(r_cords);
    lambda_2 = (K*delta_z)/(delta_r^2) * (r_cords-0.5*delta_r)./(r_cords);
    U_f = computeVelocity(r1,R,m,C,r_cords,Beta);

    lambda_1(1) = 2*lambda_0;
    lambda_1 = [0; lambda_1(1:end-1)];
    lambda_2 = [lambda_2(2:end); 0];

    sol = zeros(h+1,k+1);
    sol(:,1) = 0.5;

    main_diag_star = U_f + lambda_0;
    star_mat = tridiag(-lambda_2/2, main_diag_star, -lambda_1/2, h);
    G_star = solveStep(star_mat, U_f.*sol(1:h,1));

    main_diag_one = 3*U_f + 2*lambda_0;
    one_mat = tridiag(-lambda_2, main_diag_one, -lambda_1, h);
    sol(1:h,2) = solveStep(one_mat, U_f.*(4*G_star-sol(1:h,1)));

    for i = 3:k+1
        % max(0,.) guards the spline overshooting R = 1 by ~1e-5
        steps_plaque = max(0, floor((1-r_vals(i))/delta_r));
        mat_size = h-steps_plaque;

        r_cords = (r1:delta_r:1-(1+steps_plaque)*(delta_r))';
        lambda_1 = (K*delta_z)/(delta_r^2) * (r_cords+0.5*delta_r)./(r_cords);
        lambda_2 = (K*delta_z)/(delta_r^2) * (r_cords-0.5*delta_r)./(r_cords);
        U_f = computeVelocity(r1,(R-delta_r*steps_plaque),m,C,r_cords,Beta);
        main_diag = 3*U_f + 4*lambda_0;

        lambda_1(1) = 2*lambda_0;
        lambda_1 = [0; lambda_1(1:end-1)];
        lambda_2 = [lambda_2(2:end); 0];

        A = tridiag(-2*lambda_2, main_diag, -2*lambda_1, mat_size);
        b = (U_f.*(4*sol(1:h-steps_plaque,i-1)-sol(1:h-steps_plaque,i-2)));

        sol(1:h-steps_plaque,i) = solveStep(A, b);
    end

    function A = tridiag(lower, main, upper, n)
        % for the Dirichlet BC the r1 row becomes G(r1) = 0; it is set in
        % the diagonals (upper(2) is entry (1,2)) rather than by editing
        % the sparse matrix, which is slow
        if dirichlet
            main(1) = 1;
            upper(2) = 0;
        end
        A = spdiags([lower main upper],[-1 0 1],n,n);
    end

    function G = solveStep(A, b)
        if dirichlet
            b(1) = 0;
        end
        G = A\b;
    end
end
