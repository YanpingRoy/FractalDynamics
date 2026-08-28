function [ x, y ] = VELOCITY_POSITION( vx, vy )
%UNTITLED5 此处显示有关此函数的摘要
%   此处显示详细说明

dt = 2;%sec

trajectoryStep = length(vx);

x = zeros(1, trajectoryStep + 1);    y = zeros(1, trajectoryStep + 1);

for itS = 1:trajectoryStep
    x(itS + 1) = x(itS) + vx(itS) * dt;
    
    y(itS + 1) = y(itS) + vy(itS) * dt;
end


end

