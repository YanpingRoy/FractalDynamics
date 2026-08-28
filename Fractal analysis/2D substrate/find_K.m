K=2:100;
HFD_c = zeros(length(K),1);
for i = 1:length(K) %for averaging



    % HFD
    [HFD_c(i,1)] = Higuchi_Fractal_Dimension(traj_x(27,:),traj_y(27,:),K(i));

end
% normalized HFD
HFD_c1 = HFD_c;
HFD_c1(HFD_c1 < 1) = 1;
HFD_c1(HFD_c1 > 1.5) = 1.5;

min_HFD = 1;
max_HFD = 1.5;

HFD_c2 = (HFD_c1-min_HFD)/(max_HFD-min_HFD);

plot(1:99,HFD_c','o')