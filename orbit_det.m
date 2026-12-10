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

% Define symbolic variables
syms x1 x2 x3 x4 real
syms Xs Ys Xs_dot Ys_dot real
syms u1 u2 w1 w2 real

% Define state and input vectors
x = [x1; x2; x3; x4];
u = [u1; u2];
w = [w1; w2];

% Define orbital radius
r = sqrt(x1^2 + x3^2);

% Define nonlinear state equations
f = [
    x2;
    -mu*x1/r^3 + u1;
    x4;
    -mu*x3/r^3 + u2
];

% Relative position
dX = x1 - Xs;
dY = x3 - Ys;

% Relative velocity
dX_dot = x2 - Xs_dot;
dY_dot = x4 - Ys_dot;

% Nonlinear measurement equations
rho = sqrt(dX^2 + dY^2);
rho_dot = (dX*dX_dot + dY*dY_dot)/rho;
phi = atan(dY/dX);

% Measurement vector for an arbitrary station i
h_i = [rho; rho_dot; phi];

% Calculate symbolic Jacobians
A = simplify(jacobian(f, x));
B = simplify(jacobian(f, u));
Gamma = simplify(jacobian(f, w));
C_i = simplify(jacobian(h_i, x), 'Steps', 100);
D_i = simplify(jacobian(h_i, u));

% Display results
disp('A =');
pretty(A)

disp('B =');
pretty(B)

disp('Gamma =');
pretty(Gamma)

disp('C_i =');
pretty(C_i)

disp('D_i =');
pretty(D_i)

% Convert continuous-time linearized model to discrete-time model
% for simulation with a 10 s sampling interval

dt = 10; % seconds

Ah = [A, B;
        zeros(2,6)];

L = expm(Ah*dt);
F = L(1:4,1:4);
G = L(1:4,5:6);

% Preallocate time and perturbation state vectors
t = 0:dt:2*pi()/w0; % Time vector [s]
dx = zeros(4, length(t)); % Perturbation state vector

% Define nominal state
xnom = [r0*cos(w0*t);
        -r0*w0*sin(w0*t);
        r0*sin(w0*t);
        r0*w0*cos(w0*t)];

% Initialize perturbation state
dx(:,1) = [2; 1; -2; 3];

% Nominal state transition matrix
% Convert symbolic F matrix to a numerical function
F_func = matlabFunction(F, 'Vars', {x1, x3});

% Preallocate array
N = size(xnom, 2);
F_all = zeros(4, 4, N);

% Evaluate F along the nominal trajectory
for i = 1:N
    F_all(:,:,i) = F_func(xnom(1,i), xnom(3,i));
end

% Compute perturbation states over time
for i = 2:length(t)
    dx(:, i) = F_all(:,:,i-1) * dx(:, i-1);
end

