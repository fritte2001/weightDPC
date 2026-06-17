function x_out = simTanks(u, x)
    Ts = 1;
    % integrate with smaller internal step
    tspan = 0:0.01:Ts;

    % avoid negative levels
    x = max(x, 1e-6);
    [~, xsim] = ode45(@(t,x) tank_dynamics(t, x, u), tspan, x);

    % return state at next sample
    x_out = xsim(end, :)';
    function dx = tank_dynamics(~, x, u_now)
        % states
        x1 = max(x(1), 1e-6);
        x2 = max(x(2), 1e-6);

        % nonlinear parameters
        theta1 = 1/sqrt(x1);
        theta2 = 1/sqrt(x2);

        % system matrices
        A = [ -0.9040*theta1,              0;
               0.9040*theta1,   -0.508*theta2 ];

        B = [0.258;
             0];

        % dynamics
        dx = A*x + B*u_now;
    end
end
