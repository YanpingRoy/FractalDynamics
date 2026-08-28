function [trajectory_x, trajectory_y] = TRAJECTORY_2D_SIM(px, py, sx, sy, sigpos)
%TRAJECTORY
%PRODUCE CELL'S TRAJECTORY
%传入参数为行向量

dt = 0.1*2;%sec
% global dt;

trajectoryStep = length(px);

trajectoryPoint = trajectoryStep + 1;

trajectory_x = zeros(1, trajectoryPoint);    trajectory_y = zeros(1, trajectoryPoint);

trajectory_vx = zeros(1, trajectoryStep);    trajectory_vy = zeros(1, trajectoryStep);


%x = [0.0, 0.0];    y = [0.0, 0.0];
dx = [0.0 0.0];    dy = [0.0 0.0];


%x(1) = sigpos * normrnd( 0, 1 );   y(1) = sigpos * normrnd( 0, 1 );

%第0个点
%x(1) = 0.0;    y(1) = 0.0;
trajectory_x(1) = 0.0;    trajectory_y(1) = 0.0;

%第一次迭代，但不放入循环中
trajectory_vx(1) = sx(1);    trajectory_vy(1) = sy(1);%第一个速度

dx(1) = sx(1) * dt;    dy(1) = sy(1) * dt;%第一个位移

trajectory_x(2) = trajectory_x(1) + dx(1);	trajectory_y(2) = trajectory_y(1) + dy(1); %第一个点

for itS =2:trajectoryStep

    %根据第一个速度计算第二个速度
    noise_x = normrnd(0, 1);    noise_y = normrnd(0, 1); 
    
    alpha_x = 1.0 - dt / px(itS);    alpha_y = 1.0 - dt / py(itS);
    fx = sqrt( sx(itS)^2 * dt^3 / px(itS) );    fy = sqrt( sy(itS)^2 * dt^3 / py(itS) );
    
    %记录速度
    dx(2) = alpha_x * dx(1) + fx * noise_x;		dy(2) = alpha_y * dy(1) + fy * noise_y;		
    trajectory_vx(itS) = dx(2)/dt;    trajectory_vy(itS) = dy(2)/dt;
    
    %记录坐标    
    %根据第一个坐标点计算第二个坐标点
    %x(2) = x(1) + dx(1);	y(2) = y(1) + dy(1);    
    
    noise_pos_x = normrnd(0, 1);    noise_pos_y = normrnd(0, 1);
    trajectory_x(itS + 1) = trajectory_x(itS) + dx(2) + sigpos(itS) * noise_pos_x;    trajectory_y(itS + 1) = trajectory_y(itS) + dy(2) + sigpos(itS) * noise_pos_y;


    %x(1) = x(2);	y(1) = y(2);			
    dx(1) = dx(2);	 dy(1) = dy(2);

end 


end

