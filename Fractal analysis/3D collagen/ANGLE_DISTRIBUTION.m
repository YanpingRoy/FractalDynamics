function [ angle_x, angle_p, angle_p_x ] = ANGLE_DISTRIBUTION( vx, vy, v, tau, bin_n )
%UNTITLED 此处显示有关此函数的摘要
%   此处显示详细说明

trajectory_step = length(vx);

angle_number = trajectory_step - tau;%推导规律 


angle_x = zeros(1, angle_number);    angle_y = zeros(1, angle_number);
% angle_p = [];
% angle_p_x = zeros(1, bin_n);

  
for ia = 1:angle_number%计算后一个速度矢量相对于前一个偏转的角度
    %相邻速度的模长
    mold_v0 = norm([vx(ia), vy(ia)], 2);    mold_v1 = norm([vx(ia+tau), vy(ia+tau)], 2); 

    if mold_v0 == 0.0%模长为0
        mold_v0 = 1e-8;
    end
    if mold_v1 == 0.0
        mold_v1 = 1e-8;
    end
    mold_v01 = mold_v0 * mold_v1;


    angle_x(1,ia) = acos(dot([vx(ia), vy(ia)], [vx(ia+tau), vy(ia+tau)]) / mold_v01 );

    angle_y(1,ia) = acos(dot([vx(ia), vy(ia)], [-vy(ia+tau), vx(ia+tau)]) / mold_v01 ); 


    if angle_y(1,ia) > 0.5 * pi %将其scale到-pi~pi
        angle_x(1,ia) = -angle_x(1,ia);
    end


end
    


d_angle = 2*pi/bin_n;
v_p = zeros(1, bin_n);

for ib = 1:bin_n

    for ia = 1:angle_number 
        if angle_x(1,ia) >= (-pi+(ib-1)*d_angle) && angle_x(1,ia) < (-pi+ib*d_angle)
            v_p(1,ib) = v_p(1,ib)+v(1,ia+1); %第一个对应-pi
        end
    end
end

% eliminate the effect of 0 on prob, and the entropy
v_sum = sum(v(1,2:end)); 

for ib = 1:bin_n

    if v_p(1,ib) == 0
        v_p(1,ib) = 1e-8;
        v_sum = v_sum + 1e-8;
    end

end

% velocity to prob
angle_p = v_p./v_sum;

angle_p_x = -pi+0.5*d_angle:d_angle:pi-0.5*d_angle;%bin的中心

end

