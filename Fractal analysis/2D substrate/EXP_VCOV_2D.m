function [ expVCOV_2D ] = EXP_VCOV_2D( vx, vy, tauNumber )
%EXP_VCOV 
%   compute experimental VCOV

trajectoryStep = length(vx);

VCOV = zeros(1, tauNumber);

for itN = 0:tauNumber-1
    
    Ax = mean( vx(1 : trajectoryStep - itN), 2 );
    Ay = mean( vy(1 : trajectoryStep - itN), 2 );


    Bx = mean( vx(itN + 1 : trajectoryStep), 2 );
    By = mean( vy(itN + 1 : trajectoryStep), 2 );


    VCOV(itN + 1) = sum( ( vx(1 : trajectoryStep - itN) - Ax ) .* ( vx(1 + itN : trajectoryStep) - Bx ) + ( vy(1 : trajectoryStep - itN) - Ay ) .* ( vy(1 + itN : trajectoryStep)  -By ) )...
        / ( trajectoryStep - itN - 1 );
end

expVCOV_2D = VCOV;

end
