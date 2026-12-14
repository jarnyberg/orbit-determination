clear; clc;

% Constants
mu = 398600;          % Earth's gravitational parameter [km^3/s^2]
Re = 6378;            % Earth's radius [km]
h = 300;              % Initial orbital altitude [km]
r0 = Re + h;          % Nominal orbital radius [km]
we = 2*pi/86400;      % Earth's angular velocity [rad/s]

% Derived Orbital Parameters
w0 = sqrt(mu/r0^3);   % Nominal orbital angular velocity [rad/s]
v0 = r0*w0;           % Nominal orbital speed [km/s]
T0 = 2*pi/w0;         % Nominal orbital period [s]

% Nominal Initial Conditions
x1_0 = r0;              % Initial X position [km]
x2_0 = 0;           % Initial X velocity [km/s]
x3_0 = 0;               % Initial Y position [km]
x4_0 = v0;          % Initial Y velocity [km/s]

x0 = [x1_0; x2_0; x3_0; x4_0];

% Ground Station Parameters
N_stations = 12;      % Number of ground stations
theta_spacing = pi/6; % Angular separation [rad]
theta0 = (0:N_stations-1)*theta_spacing;

% Define nonlinear state equations
% f = [
%     x2;
%     -mu*x1/r^3 + u1;
%     x4;
%     -mu*x3/r^3 + u2
% ];

% % Relative position
% dX = x1 - Xs;
% dY = x3 - Ys;
% 
% % Relative velocity
% dX_dot = x2 - Xs_dot;
% dY_dot = x4 - Ys_dot;
% 
% % Nonlinear measurement equations
% rho = sqrt(dX^2 + dY^2);
% rho_dot = (dX*dX_dot + dY*dY_dot)/rho;
% phi = atan(dY/dX);
% 
% % Measurement vector for an arbitrary station i
% h_i = [rho; rho_dot; phi];

dt = 10; % seconds

% Preallocate time and perturbation state vectors
t = 0:dt:2*pi()/w0; % Time vector [s]
dx = zeros(4, length(t)); % Perturbation state vector

% Define nominal state
xnom = [r0*cos(w0*t);
        -r0*w0*sin(w0*t);
        r0*sin(w0*t);
        r0*w0*cos(w0*t)];

% Initialize perturbation
dx(:,1) = [2; 0.002; -2; 0.004];

for k = 1:length(t)-1

    % Evalulate Jacobian at nominal state
    A_k = dynamicsJacobian(xnom(:,k), mu);

    % Discretize dynamics
    F_k = expm(A_k * dt);

    % Propagate perturbation
    dx(:,k+1) = F_k * dx(:,k);

end

% Reconstruct the perturbed state trajectory
xPerturbed = xnom + dx;

% Plot nominal and perturbed orbital trajectories
figure;
plot(xnom(1,:), xnom(3,:), 'b--', 'LineWidth', 1.5);
hold on;
plot(xPerturbed(1,:), xPerturbed(3,:), 'g-', 'LineWidth', 1.5);
plot(0, 0, 'ko', 'MarkerFaceColor', 'k');
axis equal;
grid on;
xlabel('X Position [km]');
ylabel('Y Position [km]');
legend('Nominal Orbit', 'Perturbed Orbit', 'Earth', 'Location', 'best');
title('Nominal and Perturbed Orbital Trajectories');

% Plot each state on its own axis
labels = {'X [km]', ...
          'Xdot [km/s]', ...
          'Y [km]', ...
          'Ydot [km/s]'};

figure;

for j = 1:4

    subplot(4,1,j);

    plot(t,xnom(j,:),'b--');
    hold on;
    plot(t,xPerturbed(j,:),'g-');

    ylabel(labels{j});
    grid on;

end

xlabel('Time [s]');
sgtitle('Nominal and Perturbed State Trajectories');

% Nonlinear system with ode45

% No control input
u = [0; 0];

% Propagate the nonlinear perturbed trajectory for comparison
initialPerturbedState = xPerturbed(:,1);

% Initial total state
x0_nl = xnom(:,1) + dx(:,1);

[tNonlinear, nonlinearState] = ode45(@(t,x) orbitDynamics(x,u,mu), t, x0_nl);

% Plot nonlinear and linearized perturbed trajectories
figure;
plot(xnom(1,:), xnom(3,:), 'b--', 'LineWidth', 1.5);
hold on;
plot(xPerturbed(1,:), xPerturbed(3,:), 'g-', 'LineWidth', 1.5);
plot(nonlinearState(:,1), nonlinearState(:,3), 'r:', 'LineWidth', 1.5);
plot(0, 0, 'ko', 'MarkerFaceColor', 'k');
axis equal; grid on;
xlabel('X Position [km]'); ylabel('Y Position [km]');
legend('Nominal Orbit', 'Linearized Perturbation', 'Nonlinear Propagation', 'Earth');
title('Linearized and Nonlinear Perturbed Trajectories');



