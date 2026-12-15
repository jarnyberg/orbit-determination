% Evaluate time-dependent Jacobian matrix

function A = dynamicsJacobian(x,mu)
    x1 = x(1);
    x3 = x(3);

    r = sqrt(x1^2 + x3^2); % radius

    % Partial derivatives calculated by hand in problem 1
    A21 = mu*(2*x1^2 - x3^2)/r^5;
    A23 = 3*mu*x1*x3/r^5;
    A41 = A23;
    A43 = mu*(2*x3^2-x1^2)/r^5;

    % Jacobian for A
    A = [0    1    0    0;
         A21  0    A23  0;
         0    0    0    1;
         A41  0    A43  0];

end
