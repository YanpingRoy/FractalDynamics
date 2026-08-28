function [ expMSD_2D ] = EXP_MSD_2D( x, y, tauNumber )
%EXP_MSD 
%   compute experimental MSD

MSD = zeros(1, tauNumber);

trajectoryStep = length(x) - 1;

for itN = 0:tauNumber-1
    
	MSD(itN + 1) = mean((x(1 + itN : trajectoryStep) - x(1 : trajectoryStep - itN)).^2.0 + ( y(1 + itN : trajectoryStep) - y(1 : trajectoryStep - itN) ).^2.0, 2);
    
    
end


expMSD_2D = MSD;
	

end

