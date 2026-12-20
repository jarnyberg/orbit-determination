% Measurements generated using nonlinear equations
function ySim = generateMeasurements(x,tvec,v,we,Re,N_stations)

    ySim = cell(1,length(tvec));

    for k = 1:length(tvec)

        % Empty measurement matrix for current time step
        measurements = zeros(4,0);

        for i = 1:N_stations

            % Ground station state
            xst = stationState(i,tvec(k),we,Re);

            if stationVisible(x(:,k),xst)

                % Calculate noiseless measurements
                yi = measurementModel(x(:,k),xst);

                % Add measurement noise
                yi = yi + v(:,k,i);

                % Wrap angle measurement
                yi(3) = wrapRadAngles(yi(3));

                % Append measurements and station ID
                measurements(:,end+1) = [yi; i];

            end
        end

        % Store all available measurements at time step k
        ySim{k} = measurements;

    end
    
end