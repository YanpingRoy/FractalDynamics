function [ expPOWER_2D ] = EXP_POWER_2D( vx, vy, frequencyNumber )
%EXP_POWER 
%   compute experimental power spectrum

dt = 2;%sec

% global dt;

trajectoryStep = length(vx);

exp_power = zeros(1, frequencyNumber);

for ifN = 1:frequencyNumber


    temp_x1 = sum( vx .* cos( 2 * pi * (1:trajectoryStep) * ifN / trajectoryStep ), 2 );
    temp_x2 = sum( vx .* sin( 2 * pi * (1:trajectoryStep) * ifN / trajectoryStep ), 2 );

    temp_y1 = sum( vy .* cos( 2 * pi * (1:trajectoryStep) * ifN / trajectoryStep ), 2 );
    temp_y2 = sum( vy .* sin( 2 * pi * (1:trajectoryStep) * ifN / trajectoryStep ), 2 );	

    
    exp_power(ifN) = dt * ( temp_x1*temp_x1 + temp_x2*temp_x2 + temp_y1*temp_y1 + temp_y2*temp_y2 ) / trajectoryStep;

end

expPOWER_2D = exp_power;

end




