function R = stenosisRadius(z)
    % Non-dimensional vessel radius R(z) on z in [0,2], built from the
    % digitized plaque cross-section areas of Back et al. (1984), as in
    % Orizaga et al. (2020).
    %
    % Data rows 16:end-2 (the stenosed segment) are converted to radii,
    % scaled by the healthy radius Ro = 1.54, and mapped onto
    % z in [0.51, 1.49]. The healthy regions [0,0.5] and [1.5,2] are
    % padded with R = 1, and the whole profile is splined.

    % [axial position, cross-section area] pairs, Back et al. (1984)
    data = [2.9 7.4;3.2 7.5;3.5 7.3;3.7 7.6;4.0 7.5;4.3 7.5;4.6 7.5;4.9 7.6;5.2 7.7; ...
        5.5 7.7;5.8 7.6;6.1 7.6;6.4 7.5;6.6 7.6;6.9 7.6;7.2 7.4;7.5 7.3;7.8 7.1;8.1 7.1; ...
        8.4 7.0;8.7 6.7;9.0 6.8;9.3 6.6;9.5 6.1;9.8 6.1;10.1 5.8;10.4 5.8;10.7 5.7;11.0 5.7; ...
        11.3 5.6;11.6 5.4;11.9 5.3;12.2 5.2;12.5 5.1;12.7 4.9;13.0 5.0;13.3 4.9;13.6 4.8;13.9 4.8; ...
        14.2 4.9;14.5 5.0;14.8 5.1;15.1 5.0;15.4 4.9;15.6 4.8;15.9 4.7;16.2 4.5;16.5 4.4;16.8 4.1; ...
        17.1 3.9;17.4 4.0;17.7 4.0;18.0 4.0;18.3 3.9;18.5 3.9;18.8 4.0;19.1 4.0;19.4 4.1;19.7 4.1; ...
        20.0 4.1;20.3 4.1;20.6 4.4;20.9 4.8;21.1 5.0;21.4 5.3;21.7 5.6;22.0 5.8;22.3 6.1;22.6 6.0; ...
        22.9 6.1;23.2 6.1;23.5 6.0;23.8 5.8;24.1 5.6;24.4 5.6;24.6 5.8;24.9 6.0;25.2 6.4;25.5 6.6; ...
        25.8 6.7;26.1 6.8;26.4 6.7;26.7 6.8;27.0 6.9;27.3 7.2;27.5 7.2;27.8 7.1;28.1 7.0;28.4 6.9; ...
        28.7 7.0;29.0 7.3;29.3 7.2;29.6 7.1];

    Ro = 1.54; % healthy radius used for non-dimensionalization

    z_data = data(16:end-2, 1);
    R_data = sqrt(data(16:end-2, 2)/pi)/Ro;

    % map the stenosed segment onto [0.51, 1.49]
    z_data = 0.98*(z_data - z_data(1))/(z_data(end) - z_data(1)) + 0.51;

    z_left = 0:0.001:0.5;
    z_right = 1.5:0.001:2;
    z_knots = [z_left z_data' z_right];
    R_knots = [ones(size(z_left)) R_data' ones(size(z_right))];

    R = spline(z_knots, R_knots, z);
end
