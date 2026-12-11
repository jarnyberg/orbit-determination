% Function to implement nonlinear equations of motion
% Orbit dynamics, no noise
function xdot = orbitDynamics(x,mu)
    x1 = x(1);
    x2 = x(2);
    x3 = x(3);
    x4 = x(4);

    r = sqrt(x1^2 + x3^2);

    xdot = [x2;
            -mu*x1/r^3 + u1;
            x4;
            -mu*x3/r^3 + u2];
end