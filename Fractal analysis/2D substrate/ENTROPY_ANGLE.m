function [ entropy ] = ENTROPY_ANGLE( angle_p )
%UNTITLED2 此处显示有关此函数的摘要
%   此处显示详细说明




bin_n = length(angle_p);

% 归一化形成概率分布
% total_power = sum(angle_p, 2);
% 
% normal_power = power./total_power;



entropy = 0.0;
for i = 1:bin_n

		entropy = entropy + angle_p(1,i) * log2(angle_p(1,i));

end

entropy = -entropy / log2(bin_n);%归一化

end





