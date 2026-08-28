function [ fitMSD ] = FIT_MSD( PDS3, tau )
%FIT_MSD_D 
%   compute theoretical MSD

% global tau_n;

% MSD_1 = zeros(1,tau_n);
% MSD_2 = zeros(1,tau_n);
% MSD = zeros(1,tau_n);
							
MSD = 4 * abs(PDS3(2)) * ( tau - abs(PDS3(1)) + abs(PDS3(1)) * exp( -tau / abs(PDS3(1)) )  );%À©É¢ÏµÊý

MSD = MSD + 4 * abs(PDS3(3)^2.0);


fitMSD = MSD;


end

