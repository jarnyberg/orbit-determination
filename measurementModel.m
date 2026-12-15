% Calculate the measurement matrix from state and ground station data
function yi = measurementModel(x,xs)

    a = x(1) - xs(1);
    b = x(3) - xs(3);
    c = x(2) - xs(2);
    d = x(4) - xs(4);

    rho = sqrt(a^2 + b^2);
    rho_dot = (a*c + b*d)/rho;
    phi = atan2(b,a);

    yi = [rho; rho_dot; phi];

end
