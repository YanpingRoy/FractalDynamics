function [ fitPOWER ] = FIT_POWER( PDS3, frequency )
%FIT_POWER_S 
%   use a single lorienzian to compute theoretical power, not fit!

dt = 2;%sec


	
c_PI = pi * ( 2 * dt );


sig_2 = abs(PDS3(3)) * abs(PDS3(3)); 


c = exp( -dt / abs(PDS3(1)) );    c_2 = c * c;	   c_3 = (1-c) * (1-c);


p_a = ( ( 1-c_2 ) * 2 * abs(PDS3(2)) ) ./ ( 1 + c_2 - 2 * c * cos( c_PI * frequency ) );%注意此处的2

p_t = ( c_3 / c ) * ( abs(PDS3(1)) / dt ) * p_a + 4 * abs(PDS3(2)) * ( 1 - ( ( 1 - c_2 ) * abs(PDS3(1)) ) / ( 2 * c * dt ) );%注意此处的4


p_f = p_t + ( 4 * sig_2 ) / (dt) * ( 1 - cos( c_PI * frequency ) );%注意此处的4



fitPOWER = p_f;


end
