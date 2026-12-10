function result = run_parfor_task(task, n_sub, batch_size, jm_data_path, ...
        linearly_2d, nj_lin, nm_lin, I1_vals, I2_vals, P)
% RUN_PARFOR_TASK  Simulate one particle sub-batch for one pair of laser intensities.
% Each row of result contains one particle's final velocity [vx, vy, vz] in m/s.
% Each iteration of the parfor loop in run_all.m calls this function to simulate one sub-batch of particles.

    % Each intensity pair is assigned n_sub consecutive task numbers.
    g_idx = ceil(task / n_sub);

    % Sample a rotational state, initial position and velocity, and laser jitter
    % for each particle. The state probabilities come from jm_data_path.
    [particle_t, laser_t] = init_particles(jm_data_path, batch_size, ...
        P.x_position_fwhm, P.Dye_sigma, P.Dye_tau, ...
        P.vx_caused_tilted, P.x_init_vel_sigma, P.y_init_vel_sigma, ...
        P.z_init_vel_off,   P.z_init_vel_sigma, ...
        P.Ij_distribution,  P.Ips_z, P.Ips_y, ...
        P.t_ini, P.tend);

    % Columns 10 and 11 hold J and |M|. Add 1 because MATLAB indices start at 1.
    j_idx_t = particle_t(:,10) + 1;
    m_idx_t = particle_t(:,11) + 1;
    % Select the alignment curve for each particle's (J, |M|) state.
    % Each column gives <cos^2(theta)> at one tabulated laser intensity.
    aligned_cost_t = linearly_2d(sub2ind([nj_lin, nm_lin], j_idx_t, m_idx_t), :);

    % All particles in this sub-batch share the same two peak intensities (W/m^2).
    I1_t = repmat(I1_vals(g_idx), batch_size, 1);
    I2_t = repmat(I2_vals(g_idx), batch_size, 1);

    % laser_t holds IR timing jitter in column 3 (s) and z and y offsets in columns 4 and 5 (m).
    % The two zeros per particle initialize the previous polarizability and intensity.
    % updating positions and velocities using the optical dipole acceleration.
    result = time_integrate( ...
        particle_t(:,1:3), particle_t(:,4:6), ...
        laser_t(:,3),      laser_t(:,4:5), ...
        I1_t, I2_t, aligned_cost_t, zeros(batch_size, 2), ...
        P.lambda, P.w0z, P.w0y, P.tau, batch_size, P.tstep, P.t_ini, P.tend, false);

end
