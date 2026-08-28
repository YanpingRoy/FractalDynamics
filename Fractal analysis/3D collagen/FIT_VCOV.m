 function [ fitVCOV ] = FIT_VCOV( PDS3, tau )
%FIT_VCOV_D
%   theoretical VCOV.


dt = 2;%sec

VCOV_1 = ( 2 * abs(PDS3(1)^2.0) * ( cosh( dt / abs(PDS3(1)) )-1 ) / dt^2.0 ) * ( 2 * abs(PDS3(2)) * exp( -tau / abs(PDS3(1)) ) / abs(PDS3(1)) );%注意此处的2

VCOV = VCOV_1;

VCOV(1) = VCOV(1) + 4 * abs(PDS3(3)^2.0) / dt^2.0;%注意此处的4

VCOV(2) = VCOV(2) - 2 * abs(PDS3(3)^2.0) / dt^2.0;%注意此处的2


fitVCOV = VCOV;

end

