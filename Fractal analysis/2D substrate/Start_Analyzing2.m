
delete(gcp('nocreate'))
parpool('local', 20)
parfor i = 101:104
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


save results250807_2





