%[text] Tf SysId Implementation
function [num, den] = my_tfest_2_1(u, y, Ts, lambda_filter)
% Estimates G(s) = (b0*s + b1) / (s^2 + a1*s + a2)
% u, y: column vectors of input and output data
% Ts: sampling period (seconds)
% lambda_filter: cutoff frequency (rad/s) for Stage 1 derivative filters
%%\ cutoff bandwidth: it must be high enough to preserve the system's true dynamics, yet low enough to reject measurement noise.

    N = length(y); %% number of rows, timesteps, the data we have.
    t = (0:N-1)' * Ts;

    %%\ STAGE 1: Initialization via State-Variable Filters (SVF)
    % Create low-pass filter F(s) = lambda^2 / (s + lambda)^2 to take clean derivatives
    s = tf('s');
    F0 = (lambda_filter^2) / (s + lambda_filter)^2; 
    %%\ $F_0(s)$ — Smooths the raw signal (0th derivative).
    F1 = s * F0; %% 1st derivative in laplace domain
    F2 = s^2 * F0; %% 2nd derivative

    % Filter signals (using lsim from basic Control System Toolbox, or manual Euler/RK4)
    yf0 = lsim(F0, y, t); %% fonksiyona y'yi girdi veriyor.
    yf1 = lsim(F1, y, t);
    yf2 = lsim(F2, y, t);

    uf0 = lsim(F0, u, t);
    uf1 = lsim(F1, u, t);

    % Linear regression: yf2 = -a1*yf1 - a2*yf0 + b0*uf1 + b1*uf0
    Phi = [-yf1, -yf0, uf1, uf0];
    theta = Phi \ yf2; % Initial guess: [a1; a2; b0; b1] 
    %%\ regressor matrix containing the known filtered signals at every time step.
    %%\ MATLAB's backslash operator to compute the ordinary least-squares solution $\hat{\theta} = (\Phi^T \Phi)^{-1} \Phi^T y_{f2}$.

    %%\ STAGE 2: Nonlinear Refinement (Levenberg-Marquardt) 
    %%\ least square gives a convex cost function.
    max_iter = 50;
    tol = 1e-6;
    damping = 1e-2;
    eps_diff = 1e-6; % Step size for numerical Jacobian

    % Initial error
    y_sim = simulate_tf(theta, u, t);
    err = y - y_sim; 
    cost = err' * err; %% bu da J ama Jcost, J jacobian değil. %% bu scalar btw
    %%\ J jacobian = d(e)/d(theta), how error changes depending on input.

    for iter = 1:max_iter
        % Compute Jacobian matrix J (N x 4) via finite differences
        J = zeros(N, 4);
        for j = 1:4
            theta_pert = theta; 
            theta_pert(j) = theta_pert(j) + eps_diff; %% input %% perturbed, dürtülmüş değişken.
            y_pert = simulate_tf(theta_pert, u, t);
            J(:, j) = (y_sim - y_pert) / eps_diff; % derivative of error = y - y_sim %% derivative
        end

        % Levenberg-Marquardt update step
        H = J' * J; %% second derivative of cost function, not derivative of jacobian. %% this is aproximation btw. first order.
        g = J' * err; %% cost derivative. Product 2 is kicked into damping
        delta = -(H + damping * eye(4)) \ g;

        theta_new = theta + delta;
        y_sim_new = simulate_tf(theta_new, u, t);
        err_new = y - y_sim_new;
        cost_new = err_new' * err_new;

        % Accept or reject step
        if cost_new < cost
            theta = theta_new;
            y_sim = y_sim_new;
            err = err_new;
            cost = cost_new;
            damping = damping * 0.5; % Decrease damping (closer to Gauss-Newton)
            if norm(delta) < tol
                break;
            end
        else
            damping = damping * 5.0; % Increase damping (closer to Gradient Descent)
        end
    end

    num = [theta(3), theta(4)];       % [b0, b1]
    den = [1, theta(1), theta(2)];    % [1, a1, a2]
end

%%\ Helper: Fast State-Space Simulation (Controllable Canonical Form)
function y_out = simulate_tf(theta, u, t)
    a1 = theta(1); a2 = theta(2);
    b0 = theta(3); b1 = theta(4);

    % Controllable canonical form matrices for G(s) = (b0*s + b1)/(s^2 + a1*s + a2)
    A = [-a1, -a2; 
           1,   0];
    B = [1; 0];
    C = [b0, b1];
    D = 0;

    % Discretize using Zero-Order Hold (exact matrix exponential)
    Ts = t(2) - t(1);
    M = expm([A, B; zeros(1, 3)] * Ts);
    Ad = M(1:2, 1:2);
    Bd = M(1:2, 3);

    % Fast time-stepping loop
    N = length(u);
    x = [0; 0];
    y_out = zeros(N, 1);
    for k = 1:N
        y_out(k) = C * x + D * u(k);
        x = Ad * x + Bd * u(k);
    end
end


%[appendix]{"version":"1.0"}
%---
