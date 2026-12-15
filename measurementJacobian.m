% Evaluate time-dependent Jacobian matrix

function Ci = measurementJacobian(x,xs)

    a = x(1) - xs(1);
    b = x(3) - xs(3);
    c = x(2) - xs(2);
    d = x(4) - xs(4);

    rho = sqrt(a^2 + b^2);

    C11 = a/rho;
    C13 = b/rho;
    C21 = (c/rho) - (a*(a*c+b*d)/rho^3);
    C22 = (a/rho);
    C23 = (d/rho) - (b*(a*c+b*d)/rho^3);
    C24 = (b/rho);
    C31 = -b/rho^2;
    C33 = a/rho^2;

    % Jacobian for C
    Ci = [C11  0    C13  0;
          C21  C22  C23  C24;
          C31  0    C33  0];
end
