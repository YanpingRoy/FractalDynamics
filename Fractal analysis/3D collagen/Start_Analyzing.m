%% initial
tic

clc
clear 
close all



%% import data, determine cell n and frame n, not the min of the frame n, but the max of cell_n*frame_n

dt = 2;%sec, 不能转化为hr,因为会导致P很小，D很大。解决方案是：先看fit_power_xy_pds中d的取值情况（有无超范围），再确定是否后续计算。

filename = 'Col_Sub.xls';
sheet = 'Col';
traj_data = xlsread(filename,sheet);
all_cell_n = max(traj_data(:,1));

all_tra_xy = cell(all_cell_n,1);
all_frame_n = zeros(all_cell_n,1);

% compute frame n of each trajectory, and place each into a cell maxic
for i = 1:all_cell_n
    locate = find(traj_data(:,1)==i);
    all_tra_xy{i,1} = traj_data(locate,3:4);
    all_frame_n(i,1) = length(locate);
end

frame_n_max = max(all_frame_n);
frame_cell_total = zeros(frame_n_max,3); % frame_n, cell_n, total_frame
all_cell_index = cell(frame_n_max,1); % the trajectories big than 1- framen % 

for i = 1:frame_n_max
    frame_cell_total(i,1) = i;
    all_cell_index{i,1} = find(all_frame_n>=i);
    frame_cell_total(i,2) = length(all_cell_index{i,1});
    frame_cell_total(i,3) = frame_cell_total(i,1)*frame_cell_total(i,2);
end

total_max_index = find(frame_cell_total(:,3) == max(frame_cell_total(:,3)));
% total_max_index may be a matrix 

frame_n = frame_cell_total(total_max_index(1),1);
cell_n = frame_cell_total(total_max_index(1),2);

traj_x = zeros(cell_n,frame_n);
traj_y = zeros(cell_n,frame_n);

% choose the cell set based on the max total (frame_cell_total)
cell_set = all_cell_index{total_max_index(1),1};
for i = 1:cell_n

    traj_x(i,:) = all_tra_xy{cell_set(i),1}(1:frame_n,1)';
    traj_y(i,:) = all_tra_xy{cell_set(i),1}(1:frame_n,2)';

    traj_x(i,:) = traj_x(i,:) - traj_x(i,1);
    traj_y(i,:) = traj_y(i,:) - traj_y(i,1);

end   



%% compute velocity and denoise
step_n = frame_n-1;
angle_n = step_n-1;
time = (0:1:frame_n-1)*dt;

traj_vx = zeros(cell_n,step_n);
traj_vy = zeros(cell_n,step_n);
traj_v = zeros(cell_n,step_n);

traj_vx_1layer = zeros(cell_n,step_n);
traj_vy_1layer = zeros(cell_n,step_n);
traj_v_1layer = zeros(cell_n,step_n);
traj_x_1layer = zeros(cell_n,frame_n);
traj_y_1layer = zeros(cell_n,frame_n);

traj_vx_2layer = zeros(cell_n,step_n);
traj_vy_2layer = zeros(cell_n,step_n);
traj_v_2layer = zeros(cell_n,step_n);
traj_x_2layer = zeros(cell_n,frame_n);
traj_y_2layer = zeros(cell_n,frame_n);


% delete(gcp('nocreate'))
% parpool('local', 10)
for i = 1:cell_n
    
    % velocity
    [traj_vx(i,:),traj_vy(i,:)] = POSITION_VELOCITY(traj_x(i,:),traj_y(i,:));
    traj_v(i,:) = (traj_vx(i,:).^2 + traj_vy(i,:).^2 ).^0.5;
    
    % 1 layer denoise
    [traj_vx_1layer(i,:)] = WAVELET_NOISE_LAYER1(traj_vx(i, :));
    [traj_vy_1layer(i,:)] = WAVELET_NOISE_LAYER1(traj_vy(i, :));
    traj_v_1layer(i,:) = (traj_vx_1layer(i,:).^2 + traj_vy_1layer(i,:).^2 ).^0.5;
    [traj_x_1layer(i,:),traj_y_1layer(i,:)] = VELOCITY_POSITION(traj_vx_1layer(i,:),traj_vy_1layer(i,:));

    % 2 layer denoise
    [traj_vx_2layer(i,:)] = WAVELET_NOISE_LAYER2(traj_vx(i, :));
    [traj_vy_2layer(i,:)] = WAVELET_NOISE_LAYER2(traj_vy(i, :));
    traj_v_2layer(i,:) = (traj_vx_2layer(i,:).^2 + traj_vy_2layer(i,:).^2 ).^0.5;
    [traj_x_2layer(i,:),traj_y_2layer(i,:)] = VELOCITY_POSITION(traj_vx_2layer(i,:),traj_vy_2layer(i,:));

end
% delete(gcp('nocreate'))



%% compute three quantities
% msd
tau_n = 81;
tau = (0:1:tau_n-1)*dt;

exp_msd_xy = zeros(cell_n,tau_n);
fit_msd_xy = zeros(cell_n,tau_n);
fit_msd_xy_pds = zeros(cell_n,3);
fit_msd_xy_pss = zeros(cell_n,3);

% vac
exp_vcov_xy = zeros(cell_n,tau_n);
fit_vcov_xy = zeros(cell_n,tau_n);
fit_vcov_xy_pds = zeros(cell_n,3);
fit_vcov_xy_pss = zeros(cell_n,3);

% power
ft_freq_n = floor(0.5*step_n);
ft_freq = ((1:ft_freq_n)/(dt*step_n));

exp_power_xy = zeros(cell_n,ft_freq_n);
fit_power_xy = zeros(cell_n,ft_freq_n);
fit_power_xy_pds = zeros(cell_n,3);
fit_power_xy_pss = zeros(cell_n,3);

%initia value, lower_lim, upper_lim
pds_range = [10.0 20.0 0.05;  0.1*dt 0.0 0.0;  200.0 200.0 10.0];

delete(gcp('nocreate'))
parpool('local', 32)
parfor i = 1:cell_n

    [exp_msd_xy(i,:)] = EXP_MSD_2D(traj_x(i, :),traj_y(i, :),tau_n);
    [fit_msd_xy_pds(i,:)] = lsqcurvefit(@FIT_MSD,pds_range(1,:),tau,exp_msd_xy(i,:),pds_range(2,:),pds_range(3,:));
    [fit_msd_xy(i,:)] = FIT_MSD(fit_msd_xy_pds(i,:),tau );
    
    
    [exp_vcov_xy(i,:)] = EXP_VCOV_2D(traj_vx(i, :),traj_vy(i, :),tau_n);
    [fit_vcov_xy_pds(i,:)] = lsqcurvefit(@FIT_VCOV,pds_range(1,:),tau,exp_vcov_xy(i,:),pds_range(2,:),pds_range(3,:));
    [fit_vcov_xy(i,:)] = FIT_VCOV(fit_vcov_xy_pds(i,:),tau );

    
    [exp_power_xy(i,:)] = EXP_POWER_2D(traj_vx(i, :),traj_vy(i, :),ft_freq_n);
    [fit_power_xy_pds(i,:)] = lsqcurvefit(@FIT_POWER,pds_range(1,:),ft_freq,exp_power_xy(i,:),pds_range(2,:),pds_range(3,:));
    [fit_power_xy(i,:)] = FIT_POWER(fit_power_xy_pds(i,:),ft_freq);  
    
end
delete(gcp('nocreate'))

fit_msd_xy_pss(:,1) = fit_msd_xy_pds(:,1);    
fit_msd_xy_pss(:,2) = (2*fit_msd_xy_pds(:,2)./fit_msd_xy_pds(:,1)).^0.5;    
fit_msd_xy_pss(:,3) = fit_msd_xy_pds(:,3);

fit_vcov_xy_pss(:,1) = fit_vcov_xy_pds(:,1);    
fit_vcov_xy_pss(:,2) = (2*fit_vcov_xy_pds(:,2)./fit_vcov_xy_pds(:,1)).^0.5;    
fit_vcov_xy_pss(:,3) = fit_vcov_xy_pds(:,3);

fit_power_xy_pss(:,1) = fit_power_xy_pds(:,1);    
fit_power_xy_pss(:,2) = (2*fit_power_xy_pds(:,2)./fit_power_xy_pds(:,1)).^0.5;    
fit_power_xy_pss(:,3) = fit_power_xy_pds(:,3);


%%
% disp('fitting msd, vac, power, done!!!')
% return;



%% EAV and HFD for single cells, no t

% generate many trajectories based on fps parameters (PRW model) 
cell_n_sim = 100;
frame_n_sim = 5000;
step_n_sim = frame_n_sim-1;
angle_n_sim = step_n_sim-1;

time_sim = (0:1:frame_n_sim-1)*dt;

% calculate EAV and HFD
lag = 1;
bin_n = 20;
K = 30;

EAV_c = zeros(cell_n,1);
HFD_c = zeros(cell_n,1);

delete(gcp('nocreate'))
parpool('local', 32)
parfor i = 1:cell_n
    
        traj_x_temp = zeros(1,frame_n_sim);
        traj_y_temp = zeros(1,frame_n_sim);
        traj_vx_temp = zeros(1,step_n_sim);
        traj_vy_temp = zeros(1,step_n_sim);
        traj_v_temp = zeros(1,step_n_sim);
      
        angle_disp = zeros(1,angle_n_sim);
        angle_p = zeros(1,bin_n);
        angle_p_x = zeros(1,bin_n);
        
        EAV_temp1 = 0;
        HFD_temp1 = 0;
        
        for z = 1:cell_n_sim %for averaging

            % [traj_x_temp(1,:),traj_y_temp(1,:)] = TRAJECTORY_2D(ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,1,i),ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,1,i),...
            %     ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,2,i),ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,2,i),ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,3,i));
            
            % positional error is zero
            [traj_x_temp(1,:),traj_y_temp(1,:)] = TRAJECTORY_2D_SIM(ones(1,step_n_sim)*fit_power_xy_pss(i,1), ones(1,step_n_sim)*fit_power_xy_pss(i,1),...
                ones(1,step_n_sim)*fit_power_xy_pss(i,2), ones(1,step_n_sim)*fit_power_xy_pss(i,2),...
                ones(1,step_n_sim)*0);

            [traj_vx_temp(1,:),traj_vy_temp(1,:)] = POSITION_VELOCITY_SIM(traj_x_temp(1,:),traj_y_temp(1,:));
            traj_v_temp(1,:) = (traj_vx_temp(1,:).^2 + traj_vy_temp(1,:).^2 ).^0.5;

            % angle
            [angle_disp(1,:),angle_p(1,:),angle_p_x(1,:)] = ANGLE_DISTRIBUTION(traj_vx_temp(1,:),traj_vy_temp(1,:),traj_v_temp(1,:),lag,bin_n);
            
            % entropy based on velocity and angle
            [EAV_temp2] = ENTROPY_ANGLE(angle_p(1,:));
            EAV_temp1 = EAV_temp1+EAV_temp2;

            % HFD
            [HFD_temp2] = Higuchi_Fractal_Dimension(traj_x_temp(1,:),traj_y_temp(1,:),K);
            HFD_temp1 = HFD_temp1+HFD_temp2;

        end

        EAV_c(i,1) = EAV_temp1/cell_n_sim;

        HFD_c(i,1) = HFD_temp1/cell_n_sim;

end
delete(gcp('nocreate'))

% normalized HFD
HFD_c1 = HFD_c;
HFD_c1(HFD_c1 < 1) = 1;
HFD_c1(HFD_c1 > 1.5) = 1.5;

min_HFD = 1;
max_HFD = 1.5;

HFD_c2 = (HFD_c1-min_HFD)/(max_HFD-min_HFD);



%% wt power and fitting
wt_freq_n = 2^6;    
% wt_freq2 = zeros(1,wt_freq_n); 
wt_freq2 = [];

wt_time_n = step_n;   
% wt_time2 = (0:1:frame_n-1)*dt;
wt_time2 = [];

exp_wt_power_xy = zeros(wt_freq_n,wt_time_n,cell_n);
fit_wt_power_xy = zeros(wt_freq_n,wt_time_n,cell_n);
fit_wt_power_xy_pds = zeros(wt_time_n,3,cell_n);
fit_wt_power_xy_pss = zeros(wt_time_n,3,cell_n);

exp_wt_power_xy_1layer = zeros(wt_freq_n,wt_time_n,cell_n);
fit_wt_power_xy_1layer = zeros(wt_freq_n,wt_time_n,cell_n);
fit_wt_power_xy_pds_1layer = zeros(wt_time_n,3,cell_n);
fit_wt_power_xy_pss_1layer = zeros(wt_time_n,3,cell_n);

exp_wt_power_xy_2layer = zeros(wt_freq_n,wt_time_n,cell_n);
fit_wt_power_xy_2layer = zeros(wt_freq_n,wt_time_n,cell_n);
fit_wt_power_xy_pds_2layer = zeros(wt_time_n,3,cell_n);
fit_wt_power_xy_pss_2layer = zeros(wt_time_n,3,cell_n);


delete(gcp('nocreate'))
parpool('local', 32)
parfor i = 1:cell_n
    %% original
    [temp_wt_power_x, wt_time, wt_freq, coi_wt] = WAVELET_FT3(traj_vx(i,:),wt_time_n,wt_freq_n);%频率（y），时间(x)，细胞
    temp_wt_power_x = temp_wt_power_x .* wt_time_n;%temp为解决parfor变量分类的问题；每个时刻和傅里叶功率谱等同

    [temp_wt_power_y, ~, ~, ~] = WAVELET_FT3(traj_vy(i,:),wt_time_n,wt_freq_n);
    temp_wt_power_y = temp_wt_power_y .* wt_time_n;

    temp_wt_power_xy = temp_wt_power_x + temp_wt_power_y;
    exp_wt_power_xy(:,:,i) = temp_wt_power_xy;
    
    % fitted parameters
    temp_wt_pds = zeros(wt_time_n,3); 
    temp_wt_power = zeros(wt_time_n,wt_freq_n);
    
    for j = 1:wt_time_n
        [temp_wt_pds(j, :)] = lsqcurvefit(@FIT_POWER,pds_range(1, :),wt_freq,temp_wt_power_xy(:, j)',pds_range(2, :),pds_range(3, :));%temp_xy转换为行
        [temp_wt_power(j,:)] = FIT_POWER(temp_wt_pds(j,:),wt_freq); 
    end
    fit_wt_power_xy(:,:,i) = temp_wt_power';    
    fit_wt_power_xy_pds(:,:,i) = temp_wt_pds;  

    % d to s
    temp_wt_pss = temp_wt_pds;
    temp_wt_pss(:,2) = (2*temp_wt_pds(:,2)./temp_wt_pds(:,1)).^0.5; 
    fit_wt_power_xy_pss(:,:,i) = temp_wt_pss; 

    
    %% 1 layer denoise
    [temp_wt_power_x, ~, ~, ~] = WAVELET_FT3(traj_vx_1layer(i,:),wt_time_n,wt_freq_n);%频率（y），时间(x)，细胞
    temp_wt_power_x = temp_wt_power_x .* wt_time_n;%temp为解决parfor变量分类的问题；每个时刻和傅里叶功率谱等同

    [temp_wt_power_y, ~, ~, ~] = WAVELET_FT3(traj_vy_1layer(i,:),wt_time_n,wt_freq_n);
    temp_wt_power_y = temp_wt_power_y .* wt_time_n;

    temp_wt_power_xy = temp_wt_power_x + temp_wt_power_y;
    exp_wt_power_xy_1layer(:,:,i) = temp_wt_power_xy;
    
    % fitted parameters
    temp_wt_pds = zeros(wt_time_n,3); 
    temp_wt_power = zeros(wt_time_n,wt_freq_n);
    
    for j = 1:wt_time_n
        [temp_wt_pds(j, :)] = lsqcurvefit(@FIT_POWER,pds_range(1, :),wt_freq,temp_wt_power_xy(:, j)',pds_range(2, :),pds_range(3, :));%temp_xy转换为行
        [temp_wt_power(j,:)] = FIT_POWER(temp_wt_pds(j,:),wt_freq); 
    end
    fit_wt_power_xy_1layer(:,:,i) = temp_wt_power';    
    fit_wt_power_xy_pds_1layer(:,:,i) = temp_wt_pds;  

    % d to s
    temp_wt_pss = temp_wt_pds;
    temp_wt_pss(:,2) = (2 * temp_wt_pds(:,2) ./ temp_wt_pds(:,1)) .^0.5; 
    fit_wt_power_xy_pss_1layer(:,:,i) = temp_wt_pss; 
    
    
    %% 2 layer denoise
    [temp_wt_power_x, ~, ~, ~] = WAVELET_FT3(traj_vx_2layer(i,:),wt_time_n,wt_freq_n);%频率（y），时间(x)，细胞
    temp_wt_power_x = temp_wt_power_x .* wt_time_n;%temp为解决parfor变量分类的问题；每个时刻和傅里叶功率谱等同

    [temp_wt_power_y, ~, ~, ~] = WAVELET_FT3(traj_vy_2layer(i,:),wt_time_n,wt_freq_n);
    temp_wt_power_y = temp_wt_power_y .* wt_time_n;

    temp_wt_power_xy = temp_wt_power_x + temp_wt_power_y;
    exp_wt_power_xy_2layer(:,:,i) = temp_wt_power_xy;
    
    % fitted parameters
    temp_wt_pds = zeros(wt_time_n,3); 
    temp_wt_power = zeros(wt_time_n,wt_freq_n);
    
    for j = 1:wt_time_n
        [temp_wt_pds(j, :)] = lsqcurvefit(@FIT_POWER,pds_range(1, :),wt_freq,temp_wt_power_xy(:, j)',pds_range(2, :),pds_range(3, :));%temp_xy转换为行
        [temp_wt_power(j,:)] = FIT_POWER(temp_wt_pds(j,:),wt_freq); 
    end
    fit_wt_power_xy_2layer(:,:,i) = temp_wt_power';    
    fit_wt_power_xy_pds_2layer(:,:,i) = temp_wt_pds;  

    % d to s
    temp_wt_pss = temp_wt_pds;
    temp_wt_pss(:,2) = (2 * temp_wt_pds(:,2) ./ temp_wt_pds(:,1)) .^0.5; 
    fit_wt_power_xy_pss_2layer(:,:,i) = temp_wt_pss;
    
    wt_time2 = wt_time;
    wt_freq2 = wt_freq;
    
    
end
delete(gcp('nocreate'))

fit_wt_power_xy_pss_1_2layer_ave = (fit_wt_power_xy_pss_1layer+fit_wt_power_xy_pss_2layer)/2;

% figure()
figure()
plot(time(1,2:end),fit_wt_power_xy_pss_1layer(:,2,1),'r',time(1,2:end),fit_wt_power_xy_pss_2layer(:,2,1),'b',time(1,2:end),fit_wt_power_xy_pss_1_2layer_ave(:,2,1),'k')
title('wt s vs time')
xlabel('time')
ylabel('s')

figure()
plot(time(1,2:end),fit_wt_power_xy_pss_1layer(:,1,1),'r',time(1,2:end),fit_wt_power_xy_pss_2layer(:,1,1),'b',time(1,2:end),fit_wt_power_xy_pss_1_2layer_ave(:,1,1),'k')
title('wt p vs time')
xlabel('time')
ylabel('p')

figure()
plot(fit_power_xy_pss(:,2),fit_power_xy_pss(:,1),'ro')
title('ft p vs s')
xlabel('s')
ylabel('p')

figure()
plot(fit_wt_power_xy_pss_1_2layer_ave(:,2,1),fit_wt_power_xy_pss_1_2layer_ave(:,1,1),'ro')
title('wt p vs s')
xlabel('s')
ylabel('p')


%% generate many trajectories based on fitted parameters (PRW model) 
% cell_n_sim = 100;
% frame_n_sim = 5000;
% step_n_sim = frame_n_sim-1;
% angle_n_sim = step_n_sim-1;
% 
% time_sim = (0:1:frame_n_sim-1)*dt;

EAV_t = zeros(cell_n,step_n);
HFD_t = zeros(cell_n,step_n);

%
% lag = 1;
% bin_n = 18;
% K = 30;

delete(gcp('nocreate'))
parpool('local', 32)
parfor i = 1:cell_n
    for j = 1:step_n
        
        traj_x_temp = zeros(1,frame_n_sim);
        traj_y_temp = zeros(1,frame_n_sim);
        traj_vx_temp = zeros(1,step_n_sim);
        traj_vy_temp = zeros(1,step_n_sim);
        traj_v_temp = zeros(1,step_n_sim);
      
        angle_disp = zeros(1,angle_n_sim);
        angle_p = zeros(1,bin_n);
        angle_p_x = zeros(1,bin_n);
        
        EAV_temp1 = 0;
        HFD_temp1 = 0;
        
        for z = 1:cell_n_sim %for averaging

            % [traj_x_temp(1,:),traj_y_temp(1,:)] = TRAJECTORY_2D(ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,1,i),ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,1,i),...
            %     ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,2,i),ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,2,i),ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,3,i));
            
            % positional error is zero
            [traj_x_temp(1,:),traj_y_temp(1,:)] = TRAJECTORY_2D_SIM(ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,1,i), ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,1,i),...
                ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,2,i), ones(1,step_n_sim)*fit_wt_power_xy_pss_1_2layer_ave(j,2,i), ...
                ones(1,step_n_sim)*0);

            [traj_vx_temp(1,:),traj_vy_temp(1,:)] = POSITION_VELOCITY_SIM(traj_x_temp(1,:),traj_y_temp(1,:));
            traj_v_temp(1,:) = (traj_vx_temp(1,:).^2 + traj_vy_temp(1,:).^2 ).^0.5;

            % angle
            [angle_disp(1,:),angle_p(1,:),angle_p_x(1,:)] = ANGLE_DISTRIBUTION(traj_vx_temp(1,:),traj_vy_temp(1,:),traj_v_temp(1,:),lag,bin_n);
            
            % entropy based on velocity and angle
            [EAV_temp2] = ENTROPY_ANGLE(angle_p(1,:));
            EAV_temp1 = EAV_temp1+EAV_temp2;

            % HFD
            [HFD_temp2] = Higuchi_Fractal_Dimension(traj_x_temp(1,:),traj_y_temp(1,:),K);
            HFD_temp1 = HFD_temp1+HFD_temp2;

        end

        EAV_t(i,j) = EAV_temp1/cell_n_sim;

        HFD_t(i,j) = HFD_temp1/cell_n_sim;

    end 

i

end
delete(gcp('nocreate'))

% normalized HFD
HFD_t1 = HFD_t;
HFD_t1(HFD_t1 < 1) = 1;
HFD_t1(HFD_t1 > 1.5) = 1.5;

min_HFD = 1;
max_HFD = 1.5;

HFD_t2 = (HFD_t1-min_HFD)/(max_HFD-min_HFD);

%%
figure()
surf((EAV_t))

figure()
surf((HFD_t2))

%%
%population & time
EAV_t_cell = [mean(EAV_t,2) std(EAV_t,0,2)];
EAV_t_time = [mean(EAV_t,1)' std(EAV_t,0,1)'];

HFD_t2_cell = [mean(HFD_t2,2) std(HFD_t2,0,2)];
HFD_t2_time = [mean(HFD_t2,1)' std(HFD_t2,0,1)'];

%mean
exp_msd_xy_ave = [mean(exp_msd_xy,1)' (std(exp_msd_xy,0,1)/(cell_n)^0.5)'];


%%
save results250806


%%
toc

%%

%%
figure()
plot(1:step_n,EAV_t(1,:)','ro',1:step_n,HFD_t2(1,:)','bo',1:step_n,fit_wt_power_xy_pss_1_2layer_ave(:,1,1),'*')
xlabel('time')
ylabel('EAV HFD')
legend('EAV','HFD','p')

figure()
semilogy(1:step_n,fit_wt_power_xy_pss_1_2layer_ave(:,1,34)','bo')
xlabel('time')
ylabel('EAV HFD')
legend('EAV','HFD')

%
figure()
plot(HFD_t2(1,:),EAV_t(1,:),'ro')
xlabel('HFD')
ylabel('EAV')

hold on

plot(HFD_t2(20,:),EAV_t(20,:),'bo')
xlabel('HFD')
ylabel('EAV')

hold on

plot(HFD_t2(30,:),EAV_t(30,:),'*')
xlabel('HFD')
ylabel('EAV')

hold off

legend('no1','no20','no30')

%
figure()
plot(HFD_t2(:,1),EAV_t(:,1),'ro')

hold on
plot(HFD_t2(:,20),EAV_t(:,20),'bo')

hold on
plot(HFD_t2(:,30),EAV_t(:,30),'*')
hold off

%
figure()
plot3(HFD_t2(1,:),EAV_t(1,:),fit_wt_power_xy_pss_1_2layer_ave(:,3,1),'ro')
xlabel('HFD')
ylabel('EAV')
zlabel('sig')

%
figure()
plot3(HFD_t2(1,:),EAV_t(1,:),fit_wt_power_xy_pss_1_2layer_ave(:,1,1),'ro')
xlabel('HFD')
ylabel('EAV')
zlabel('p')

%
figure()
plot(fit_wt_power_xy_pss_1_2layer_ave(:,2,2).^2,fit_wt_power_xy_pss_1_2layer_ave(:,1,2),'o')

figure()
plot(fit_wt_power_xy_pss_1_2layer_ave(:,2,5)',traj_v(5,1:end),'o')

figure()
plot(fit_power_xy_pss(:,1),fit_power_xy_pss(:,2),'o')

%
plot(fit_power_xy_pss(:,2),HFD_c2,'o')





