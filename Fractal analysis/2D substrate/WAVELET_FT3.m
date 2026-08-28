function [ power_wt, time_wt, frequency_wt, coi_wt ] = WAVELET_FT3( vx, timeNumber,  frequencyNumber)
%UNTITLED4 此处显示有关此函数的摘要
%   此处显示详细说明

% x=1:10000;
% vx=sin(x);
% timeNumber=10000;
% frequencyNumber=256;

dt = 2;%sec
% global dt;

fs = 1 / dt;%采样频率

trajectoryStep = length(vx);%样本个数

time_wt = ((1:trajectoryStep) * dt);%时间序列

% timeNumber = trajectoryStep;

wavename = 'morl';%母小波名

totalScal = frequencyNumber;%尺度序列长度，即频率个数

frequencyC = centfrq(wavename); % 小波的中心频率

c = 2 * frequencyC * totalScal;

scals = c ./ (1 : totalScal);%尺度序列

frequency_wt = scal2frq(scals, wavename, 1 / fs); % 将尺度序列转换为频率序列

coefs = cwt(vx, scals, wavename); % 求连续小波变换系数矩阵
% coefs = abs(coefs);

power_wt = dt .* (abs(coefs).^2.0 ) ./ ( timeNumber);%%%归一化

% figure(1)
% imagesc(time_wt, frequency_wt, power_wt);
% set(gca,'YDir','normal')
% colorbar;
% xlabel('时间 t/s');
% ylabel('频率 f/Hz');
% title('小波时频图');

 %%
tlow2low = sqrt(1*log(1/0.001));%单边cmor衰减至1%时的时间长度
tcoi41 = tlow2low * scals;%小波一半长度
bur = (tcoi41 < trajectoryStep/2);
fcoi4 = frequency_wt(bur);
tcoi41 = tcoi41(bur);
tcoi42 = -tcoi41+trajectoryStep;

coi_wt = [tcoi41/fs+1; fcoi4; tcoi42/fs+1; fcoi4];

% hold on
% plot(tcoi41/fs+1,fcoi4,'r','LineWidth',2)
% plot(tcoi42/fs+1,fcoi4,'r','LineWidth',2)
% hold off
% vxDenoise = A1;

end

