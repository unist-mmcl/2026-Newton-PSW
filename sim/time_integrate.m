function velocity = time_integrate(position, velocity, Ij, Ips, I1_vec, I2_vec, ...
        aligned_cost, last_data, lambda, w0z, w0y, tau, MAX, tstep, t_ini, tend, use_gpu)
% TIME_INTEGRATE  Euler integration.
%
% Optional use_gpu argument
%   true    — Use the GPU for standalone runs
%   false   — Use the CPU (recommended when called from a parfor worker)
%   omitted — Detect GPU availability automatically

    if nargin < 17
        use_gpu = gpuDeviceCount('available') > 0;
    end

    if use_gpu
        %% GPU path with automatic batch sizing based on available VRAM
        % Estimate how many molecules fit in one GPU batch, up to the total number of molecules (MAX).
        g_dev = gpuDevice;  % Get the current GPU to read its name and available memory.
        nI = size(aligned_cost, 2);  % Count the intensity samples in each particle's alignment table row.
        bytes_per_particle = nI * 8 + 250;  % Estimate 8 bytes per alignment sample (double) plus 250 bytes for other per-particle data.
        gpu_batch_size = floor(g_dev.AvailableMemory * 0.8 / bytes_per_particle);  % Fit whole particles into 80% of available GPU memory, leaving 20% in reserve.
        gpu_batch_size = min(gpu_batch_size, MAX);  % Cap the batch size at the total number of particles in this call.

        n_batches = ceil(MAX / gpu_batch_size);  % Round up to include the last batch even if it is only partly filled.
        fprintf('  GPU: %s | %.2f GB available | up to %d particles per batch | %d batches\n', ...  % Print a summary of the GPU and the planned batches.
            g_dev.Name, g_dev.AvailableMemory/1e9, gpu_batch_size, n_batches);  % Report the GPU name, free memory in GB, particles per full batch, and batch count.

        tic; 
        for b = 1:n_batches  
            idx   = ((b-1)*gpu_batch_size + 1) : min(b*gpu_batch_size, MAX);  % Select this batch's particle indices, stopping at MAX for the final batch.
            b_sz  = numel(idx);  % Count the particles actually included in this batch.
            velocity(idx,:) = gpu_batch( ...  % Store the final velocities in the original rows for these particles.
                position(idx,:), velocity(idx,:), Ij(idx), Ips(idx,:), ...  
                I1_vec(idx), I2_vec(idx), aligned_cost(idx,:), last_data(idx,:), ...  
                lambda, w0z, w0y, tau, b_sz, tstep, t_ini, tend);  
        end  
        fprintf('  Completed in %.1f s\n', toc);  % Print the elapsed time for the batch loop in seconds.

    else
        %% CPU path with multithreaded BLAS for parfor workers or systems without a GPU
        t = t_ini;  
        while t < tend  
            position = position + velocity .* tstep;  % Advance each particle's position using its velocity at the start of this step.
            [~, last_data, a, ~] = axay_opt_partial( ...  % Get the acceleration and keep the updated polarizability and local intensity for the next step.
                position, t + Ij, I1_vec, I2_vec, ...  
                aligned_cost, last_data, Ips, lambda, w0z, w0y, tau, MAX);  
            velocity = velocity + a .* tstep;  % Update each velocity using the acceleration over one time step.
            t = t + tstep;  % Advance the simulation clock by one time step.
        end  
    end  
end  

% gpu_batch integrates one batch of particle trajectories on the GPU and returns the final velocities to the CPU.
function velocity = gpu_batch(position, velocity, Ij, Ips, I1_vec, I2_vec, ...
        aligned_cost, last_data, lambda, w0z, w0y, tau, MAX, tstep, t_ini, tend)
    position     = gpuArray(position);
    velocity     = gpuArray(velocity);
    aligned_cost = gpuArray(aligned_cost);
    I1_vec       = gpuArray(I1_vec);
    I2_vec       = gpuArray(I2_vec);
    Ij           = gpuArray(Ij);
    Ips          = gpuArray(Ips);
    last_data    = gpuArray(last_data);

    t = t_ini;
    while t < tend
        position = position + velocity .* tstep;
        [~, last_data, a, ~] = axay_opt_partial( ...
            position, t + Ij, I1_vec, I2_vec, ...
            aligned_cost, last_data, Ips, lambda, w0z, w0y, tau, MAX);
        velocity = velocity + a .* tstep;
        t = t + tstep;
    end
    velocity = gather(velocity);
end
