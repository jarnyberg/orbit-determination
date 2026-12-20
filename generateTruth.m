% Truth model using nonlinear equations
function xTrue = generateTruth(tvec,x0,w,mu)

    dt = tvec(2) - tvec(1);
    u_zero = [0;0];

    % Initial true state
    xTrue = zeros(4,length(tvec));
    xTrue(:,1) = x0;

    for k = 1:length(tvec)-1

        % Disturbance for current sampling interval
        wk = w(:,k);

        % Integrate nonlinear dynamics for one interval
        [~,xSolution] = ode45( ...
            @(t,x) orbitDynamics(x,u_zero,wk,mu), ...
            [0 dt],xTrue(:,k));

        % Store final state (take the transpose to make a column vector)
        xTrue(:,k+1) = xSolution(end,:)';

    end

end