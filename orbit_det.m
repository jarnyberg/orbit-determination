clear; clc;
close all;

% Provided Qtrue, Rtrue, and measurement data
load('orbitdeterm_finalproj_KFdata.mat')
%load("C:\Users\musta\Downloads\orbitdeterm_finalproj_KFdata.mat");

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

dt = 10; % seconds
N_steps = 1400; % propagation intervals (to match given data later on)
tvec = (0:N_steps)*dt;
N = length(tvec); % number of samples

%% Linearized Discrete Time Dynamics

% Preallocate perturbation state vector
dx = zeros(4, N); % Perturbation state vector

% Define nominal state
xnom = [r0*cos(w0*tvec);
        -r0*w0*sin(w0*tvec);
        r0*sin(w0*tvec);
        r0*w0*cos(w0*tvec)];

% Initialize perturbation
dx(:,1) = [2; 0.002; -2; 0.004];

for k = 1:N-1

    % Evalulate Jacobian at nominal state
    A_k = dynamicsJacobian(xnom(:,k), mu);

    % Discretize dynamics
    F_k = expm(A_k * dt);

    % Propagate perturbation
    dx(:,k+1) = F_k * dx(:,k);

end

% Reconstruct the perturbed state trajectory
xPerturbed = xnom + dx;

% Plot each state on its own axis
stateLabels = {'X [km]', ...
          'Xdot [km/s]', ...
          'Y [km]', ...
          'Ydot [km/s]'};

% Linearized DT Dynamics Plot
figure;
for j = 1:4
    subplot(4,1,j);
    plot(tvec,xPerturbed(j,:));
    plot(tvec,xnom(j,:))
    ylabel(stateLabels{j});
    grid on;
end
xlabel('Time [s]');
sgtitle('States vs. Time, Linearized Approximate Dynamics Simulation');

% Linearized Perturbations Plot
figure;
for j = 1:4
    subplot(4,1,j);
    plot(tvec,dx(j,:));
    ylabel(stateLabels{j});
    grid on;
end
xlabel('Time [s]');
sgtitle('Linearized Approx. Perturbations vs. Time')

%% Nonlinear system with ode45

% No control input, no process noise
u_zero = [0; 0];
w_zero = [0; 0];

% Propagate the nonlinear perturbed trajectory for comparison
initialPerturbedState = xPerturbed(:,1);

% Set ode45 tolerances
options = odeset('RelTol',1e-12,'AbsTol',1e-12);

[tNonlinear, nonlinearState] = ode45(@(tvec,x) orbitDynamics(x,u_zero,w_zero,mu), tvec, initialPerturbedState, options);
nonlinearState = nonlinearState'; % transpose to match matrix convention

figure;
% Nonlinear Simulation of System Dynamics Plot
for j = 1:4
    subplot(4,1,j);
    plot(tvec,nonlinearState(j,:),'g-');
    ylabel(stateLabels{j});
    grid on;
end
xlabel('Time [s]');
sgtitle('States vs. Time, Full Nonlinear Dynamics Simulation');

% Error between discretized and nonlinear simulations
figure;
for j = 1:4
    subplot(4,1,j);
    plot(tvec,nonlinearState(j,:)-xPerturbed(j,:));
    ylabel(stateLabels{j});
    grid on;
end
xlabel('Time [s]');
sgtitle('Error, nonlinear and discretized state');

%% Measurements

% Precalculate station states and store in 3-dim matrix
% state x time step x station ID
xs_all = zeros(4,N,N_stations); 

for k = 1:N
    for i = 1:N_stations
        xs_all(:,k,i) = stationState(i,tvec(k),we,Re);
    end
end

% Generate nonlinear, nominal measurements
nonlinearMeasurement = nan(3,N,N_stations);
linearizedMeasurement = nan(3,N,N_stations);

for k = 1:N
    for i = 1:N_stations

        % Extract station state
        xs = xs_all(:,k,i);
        
        % Check whether the spacecraft is visible from the station
        if stationVisible(nonlinearState(:,k),xs)

            % Calculate nonlinear measurements
            nonlinearMeasurement(:,k,i) = measurementModel(nonlinearState(:,k),xs);

            % Calculate nominal measurements
            nominalMeasurement = measurementModel(xnom(:,k),xs);

            % Measurement Jacobian
            Ci = measurementJacobian(xnom(:,k),xs);

            % Calculate linearized measurements
            linearizedMeasurement(:,k,i) = nominalMeasurement + Ci*dx(:,k);

        end
    end
end

% Plot each measurement on its own axis
measurementLabels = {'$\rho^i$ [km]', ...
          '$\dot{\rho}^i$ [km/s]', ...
          '$\phi^i$ [rad]'};
colors = lines(N_stations);

% Linearized Model Approx Measurements Plot
figure;
for j = 1:3
    subplot(3,1,j);
    hold on;
    for i = 1:N_stations
        plot(tvec,linearizedMeasurement(j,:,i),'.','Color',colors(i,:));
    end
    ylabel(measurementLabels{j},'Interpreter','latex');
    grid on;
    hold off;
end
xlabel('Time [s]');
sgtitle('Approximate Linearized Model Data Simulation');

% Nonlinear Model Measurements Plot
figure;
for j = 1:3
    subplot(3,1,j);
    hold on;
    for i = 1:N_stations
        plot(tvec,nonlinearMeasurement(j,:,i), '.', 'Color', colors(i,:));
    end
    ylabel(measurementLabels{j},'Interpreter','latex');
    grid on;
    hold off;
end
xlabel('Time [s]');
sgtitle('Full Nonlinear Model Data Simulation');

%% Extended Kalman Filter Truth Model Testing

% Designing an EKF for the non-linear function
% Initialize EKF state and covariance
xEkf = zeros(4,length(tvec));
error_true = zeros(4,length(tvec));
P = zeros(4,4,length(tvec)); % Covariance 
% Store NEES statistics for each Monte Carlo run and time step
avg_eps_t = zeros(1, length(tvec)); 
% Store NIS statistics for each Monte Carlo run and time step
avg_eps_n = zeros(1, length(tvec)); 
n_meas_count = zeros(1, length(tvec)); % tracks total station measurements per step
xEkf(:,1) = initialPerturbedState;
P(:,:,1) = diag([1, 1e-4, 1, 1e-4]);
S = 100; %Number of monte carlo runs
% Define process and measurement noise covariances
Q = Qtrue; 
R = Rtrue;
% Prediction Step of EKF by evaluating current estimate from nonlinear model
u_zero = [0; 0];
w_zero = [0;0];

F_ekf = zeros(4,4,length(tvec));

% Predict Covariance P
Gamma = [0 0;
         1 0;
         0 0;
         0 1];

% Discrete-time process noise Jacobian
Omega = dt*Gamma;

% Initial guess of process noise covariance
Qtuning = 1*10^-10*[1 0; 0 1];
Rtune = diag([0.01, 1.0, 0.01]);
Qguess = Qtuning;

% Discrete-time state disturbance covariance
Qd = Omega*Qguess*Omega';


% Wtilde = Q;
% 
% %%Use Van Loan method to find covariance of process noise
% n = size(xEkf,1);
% 
% [A0] = dynamicsJacobian(initialPerturbedState,mu);

% M = dt*[-A0, Gamma*Wtilde*Gamma';
%             zeros(size(A0)), A0'];
% matrexp_M = expm(M);       
% invFQblock = matrexp_M(1:n,end+1-n:end);
% F0 = matrexp_M(end+1-n:end,end+1-n:end);
% Qneed_to_tune = F0*invFQblock;

% % measurement step

for s=1:S

    % Generate initial true state
    L0 = chol(P(:,:,1),'lower');
    x0_true = initialPerturbedState + L0*randn(4,1);

    % Generate the process noise
    L = chol(Qtrue,'lower');
    w = L*randn(2,length(tvec)-1);
    
    % Generate noise for all stations, only use for visible stations
    LR = chol(Rtrue,'lower');
    % Measurement component x time step x station ID
    v = zeros(3,length(tvec),N_stations);
    
    for i = 1:N_stations
        v(:,:,i) = LR*randn(3,length(tvec));
    end
    
    xTrue = generateTruth(tvec,x0_true,w,mu); %we will use This in our nees
    ySim = generateMeasurements(xTrue,tvec,v,we,Re,N_stations); 

    % START EKF

    for j = 1:length(tvec)-1
        H_ekf =[];
        [~, estimate_state] = ode45(@(t,x) orbitDynamics(x,u_zero,w_zero,mu), [tvec(j), tvec(j+1)],xEkf(:,j), options);
        xEkf(:,j+1)= estimate_state(end,:)';
        A_ekf = dynamicsJacobian(xEkf(:,j), mu);
        F_ekf = eye(4) + dt*A_ekf;
        P(:,:,j+1) = F_ekf*P(:,:,j)*F_ekf' + Qd;
        y_curr = ySim{j+1};
        sum_error = 0;
        sum_error_n = 0;
        for col = 1:size(y_curr,2)
            i = y_curr(4, col);          % 4th row = Station ID
            z = y_curr(1:3, col);        % Rows 1 to 3 = the 3 measurements
            xs_i = stationState(i, tvec(j+1), we, Re); % Station state at tvec(j+1)
        
            H_ekf = measurementJacobian(xEkf(:,j+1), xs_i);
            Inn = H_ekf * P(:,:,j+1) * H_ekf' + Rtune;
            error_n = z-measurementModel(xEkf(:,j+1), xs_i);
            % wrap angular innovation
            error_n(3) = wrapRadAngles(error_n(3)); 
            %Since NIS statistics is evaluated per measurement
            eps_n = error_n'*inv(Inn)*error_n;
            avg_eps_n(j+1) = avg_eps_n(j+1) + eps_n;
            n_meas_count(j+1) = n_meas_count(j+1) + 1;
            % Prediction step
            K_gain = P(:,:,j+1)*H_ekf'*inv(Inn);
             xEkf(:,j+1) = xEkf(:,j+1) + K_gain*error_n(:,:,1); %corrected estimate
             P(:,:,j+1) = (eye(4) - K_gain*H_ekf)*P(:,:,j+1);
        end
             error_true = xTrue(:,j+1) - xEkf(:,j+1);
             %NEES statistic
             eps_t = error_true'*inv(P(:,:,j+1))*error_true; %Normalized estimation error squared
             avg_eps_t(j+1) = avg_eps_t(j+1)+eps_t;
    end
    if s == S
        xTrue_last = xTrue;
        xEkf_last  = xEkf;
        P_last     = P;
    end
end

% Plots for 'typical' simulation instance
figure;
for j = 1:4
    subplot(4,1,j);
    plot(tvec,xTrue_last(j,:));
    ylabel(stateLabels{j});
    grid on;
end
xlabel('Time [s]');
sgtitle('Noisy Simulated Ground Truth States');


% Extract the measurements from the cell array for plotting
% Measurement component x time step x station ID
noisyMeasurement = nan(3,N,N_stations);

for k = 1:N
    for col = 1:size(ySim{k},2)
        i = ySim{k}(4,col); % station id
        noisyMeasurement(:,k,i) = ySim{k}(1:3,col);
    end
end

figure;
for j = 1:3
    subplot(3,1,j);
    hold on;
    for i = 1:N_stations
        plot(tvec,noisyMeasurement(j,:,i), '.', 'Color', colors(i,:));
    end
    ylabel(measurementLabels{j},'Interpreter','latex');
    grid on;
    hold off;
end
xlabel('Time [s]');
sgtitle('Noisy Simulated Measurement Data');

figure;
for j = 1:4
    subplot(4,1,j);
    sigma2 = 2*sqrt(squeeze(P_last(j,j,:)))';
    plot(tvec,xEkf_last(j,:)-xTrue_last(j,:),'b'); 
    hold on;
    plot(tvec,sigma2,'r--');
    plot(tvec,-sigma2,'r--');
    ylabel(stateLabels{j});
    grid on;
end
xlabel('Time [s]');
sgtitle('EKF State Estimation Errors and 2\sigma Bounds');

            
avg_eps_t = avg_eps_t/S;
validSteps = n_meas_count > 0;
avg_eps_n_plot = nan(1, length(tvec));
avg_eps_n_plot(validSteps) = avg_eps_n(validSteps) ./ n_meas_count(validSteps);

% Chi square test 
r1nees = chi2inv(0.05/2, 4*S)/S;
r2nees = chi2inv(1-0.05/2, 4*S)/S;
% chi square test
r1niss = chi2inv(0.05/2, 3*S)/S;
r2niss = chi2inv(1-0.05/2, 3*S)/S;

% Check what percentage of statistics fall inside chi bounds
NEEScoverage = 100*mean(avg_eps_t(2:N) >= r1nees & avg_eps_t(2:N) <= r2nees);
NIScoverage = 100*mean(avg_eps_n_plot(validSteps) >= r1niss & ...
    avg_eps_n_plot(validSteps) <= r2niss);

%plot Niss and Nees statistic

figure;
plot(tvec, avg_eps_n_plot, 'b', 'LineWidth', 1.2); hold on;
yline(r1niss, 'r--'); yline(r2niss, 'r--');
xlabel('Time [s]'); ylabel('Average NIS');
grid on; legend('NIS', 'Lower bound', 'Upper bound');


%Plotting the EKF estimation errors with +/- 2-sigma Bounds

err_ekf = xTrue - xEkf;
figure;
for j = 1:4
    subplot(4,1,j);
    sigma2 = 2 * sqrt(squeeze(P(j,j,:)))';
    plot(tvec, err_ekf(j,:), 'b', 'LineWidth', 1.2); hold on;
    plot(tvec, sigma2, 'r--', 'LineWidth', 1);
    plot(tvec, -sigma2, 'r--', 'LineWidth', 1);
    ylabel(stateLabels{j});
    grid on;
    if j == 1
        legend('Estimation Error', '+2\sigma Bound', '-2\sigma Bound');
    end
end
xlabel('Time [s]');
sgtitle('EKF State Estimation Errors vs. Time');
% Plot NEES statistic with chi-square confidence bounds
figure;
plot(tvec, avg_eps_t, 'b', 'LineWidth', 1.2); hold on;
yline(r1nees, 'r--'); yline(r2nees, 'r--');
xlabel('Time [s]'); ylabel('Average NEES');
grid on; legend('NEES', 'Lower bound', 'Upper bound');

%% EKF using actual measurements

for j = 1:length(tvec)-1
        H_ekf =[];
        [~, estimate_state] = ode45(@(t,x) orbitDynamics(x,u_zero,w_zero,mu), [tvec(j), tvec(j+1)],xEkf(:,j), options);
        xEkf(:,j+1)= estimate_state(end,:)';
        A_ekf = dynamicsJacobian(xEkf(:,j), mu);
        F_ekf = eye(4) + dt*A_ekf;
        P(:,:,j+1) = F_ekf*P(:,:,j)*F_ekf' + Qd;
        y_curr = ydata{j+1}; % use provided measurement data (unknown true state)
        
        for col = 1:size(y_curr,2)
            i = y_curr(4, col);          % 4th row = Station ID
            z = y_curr(1:3, col);        % Rows 1 to 3 = the 3 measurements
            xs_i = stationState(i, tvec(j+1), we, Re); % Station state at tvec(j+1)
        
            H_ekf = measurementJacobian(xEkf(:,j+1), xs_i);
            Inn = H_ekf * P(:,:,j+1) * H_ekf' + Rtune;
            error_n = z-measurementModel(xEkf(:,j+1), xs_i);
            % wrap angular innovation
            error_n(3) = wrapRadAngles(error_n(3)); 
            %Since NIS statistics is evaluated per measurement
            eps_n = error_n'*inv(Inn)*error_n;
            avg_eps_n(j+1) = avg_eps_n(j+1) + eps_n;
            n_meas_count(j+1) = n_meas_count(j+1) + 1;
            % Prediction step
            K_gain = P(:,:,j+1)*H_ekf'*inv(Inn);
             xEkf(:,j+1) = xEkf(:,j+1) + K_gain*error_n(:,:,1); %corrected estimate
             P(:,:,j+1) = (eye(4) - K_gain*H_ekf)*P(:,:,j+1);
        end
end

figure;
for j = 1:4
    subplot(4,1,j);
    sigma2 = 2 * sqrt(squeeze(P(j,j,:)))';
    plot(tvec, xEkf(j,:), 'b', 'LineWidth', 1.2); hold on;
    plot(tvec, xEkf(j,:) + sigma2, 'r--', 'LineWidth', 1);
    plot(tvec, xEkf(j,:) -sigma2, 'r--', 'LineWidth', 1);
    ylabel(stateLabels{j});
    grid on;
    if j == 1
        legend('Estimated State', '+2\sigma Bound', '-2\sigma Bound');
    end
end
xlabel('Time [s]');
sgtitle('EKF State Estimation  vs. Time');
figure;
for j = 1:4
    subplot(4,1,j);
    sigma2 = 2 * sqrt(squeeze(P(j,j,:)))';
    semilogy(tvec, sigma2, 'r', 'LineWidth', 1.2);
    ylabel(['2\sigma ' stateLabels{j}]);
    grid on;
end
xlabel('Time [s]');
sgtitle('EKF 2\sigma Uncertainty Bounds vs. Time');


