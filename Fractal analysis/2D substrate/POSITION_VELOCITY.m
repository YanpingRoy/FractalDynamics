function [ vx, vy ] = POSITION_VELOCITY( x, y )
%UNTITLED5 此处显示有关此函数的摘要
%   此处显示详细说明

dt = 2;%sec
% global dt;

trajectoryStep = length(x) - 1;

vx = zeros(1, trajectoryStep);    vy = zeros(1, trajectoryStep);

for itS = 1:trajectoryStep
    vx(itS) = (x(itS + 1) - x(itS)) / dt;
    
    vy(itS) = (y(itS + 1) - y(itS)) / dt;
end


end

