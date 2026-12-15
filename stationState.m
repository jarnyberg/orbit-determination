% Returns 4x1 station state matrix for given station ID and time
function xs = stationState(i,t,we,Re)

    theta = we*t + (i-1)*pi/6;

    xs = [Re*cos(theta);
         -Re*we*sin(theta);
          Re*sin(theta);
          Re*we*cos(theta)];

end
