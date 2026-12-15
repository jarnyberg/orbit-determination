% Determine whether the spacecraft is visible given a spacecraft position
% and a station id
function visible = stationVisible(x,xs)
    
    satPos = x([1 3]);
    stationPos = xs([1 3]);
    relativePos = satPos - stationPos;
    visible = dot(stationPos,relativePos) >= 0;

end
