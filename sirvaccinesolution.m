% Define constants (all positive)
beta = 0.025;  % rate of infection
nu = 0.05;     % rate of vaccination
gamma = 0.005; % rate of recovery

% Define the initial conditions
I_0 = 0.1;
S_0 = 1 - I_0;
R_0 = 0;

% Set the initial conditions
ics = [S_0 I_0 R_0];

% Define the time span for simulation
tspan = 0:1:1000;

figure(1)

% Define the 3D grid for the quiver3 plot
[S, I, R] = meshgrid(0:0.2:1, 0:0.2:1, 0:0.2:1);

% Compute the vector field at each point
dS = -beta.*S.*I-nu.*S;
dI = beta.*S.*I-gamma.*I;
dR = gamma.*I+nu.*S;

% Normalize vectors for better visualization
magnitude = sqrt(dS.^2+dI.^2+dR.^2);
dS = dS./magnitude;
dI = dI./magnitude;
dR = dR./magnitude;

% Plot the vector field
quiver3(S, I, R, dS, dI, dR, 0.5, 'b');
view(70, 30)
hold on;

% Define the system as an anonymous function (vaccine)
ode_sys_v = @(t, sir) [
    -beta*sir(1)*sir(2)-nu*sir(1);   % dS/dt
    beta*sir(1)*sir(2)-gamma*sir(2); % dI/dt
    gamma*sir(2)+nu*sir(1);          % dR/dt
];

% Define the system as an anonymous function (no vaccine)
ode_sys_nv = @(t, sir) [
    -beta*sir(1)*sir(2);             % dS/dt
    beta*sir(1)*sir(2)-gamma*sir(2); % dI/dt
    gamma*sir(2);                    % dR/dt
];

% Solve the systems
[t_v, sol_v] = ode45(ode_sys_v, tspan, ics);    % Vaccine
[t_nv, sol_nv] = ode45(ode_sys_nv, tspan, ics); % No vaccine

% Plot the solution curves
plot3(ics(1), ics(2), ics(3), 'r.', 'markersize', 20)                     % Initial condition highlighted as a dot
plot3(sol_v(:, 1), sol_v(:, 2), sol_v(:, 3), 'r', 'LineWidth', 1.5);      % Red solid trajectory with vaccine
plot3(sol_nv(:, 1), sol_nv(:, 2), sol_nv(:, 3), 'r--', 'LineWidth', 1.5); % Red dashed trajectory with no vaccine

xlabel('S (unitless)')
ylabel('I (unitless)')
zlabel('R (unitless)')
legend('direction field', 'initial condition', 'trajectory with vaccine', 'trajectory without vaccine')
grid on
axis([0 1 0 1 0 1])
title('3D phase portrait')
hold off

% Create a component plot vs. time
figure(2)
plot(tspan, sol_v(:, 1), 'b') % S with vaccine
hold on
plot(tspan, sol_v(:, 2), 'r') % I with vaccine
plot(tspan, sol_v(:, 3), 'g') % R with vaccine
plot(tspan, sol_nv(:, 1), 'b--') % S without vaccine
plot(tspan, sol_nv(:, 2), 'r--') % I without vaccine
plot(tspan, sol_nv(:, 3), 'g--') % R without vaccine
legend('S (vaccine)', 'I (vaccine)', 'R (vaccine)', 'S (no vaccine)', 'I (no vaccine)', 'R (no vaccine)')
xlabel('Time (days)')
ylabel('Population proportion (unitless)')
grid on
title(sprintf('S_0 = %.4f, I_0 = %.4f, R_0 = %.4f\n\\beta = %.4f, \\nu = %.4f, \\gamma = %.4f\nI_{max} (vacc.) = %.4f, I_{end} (no vacc.) = %.4f, I_{max} (no vacc.) = %.4f, I_{end} (no vacc.) = %.4f', ...
    ics(1), ics(2), ics(3), beta, nu, gamma, max(sol_v(:, 2)), sol_v(end, 2), max(sol_nv(:, 2)), sol_nv(end, 2)))
hold off