function [ vxDenoise ] = WAVELET_NOISE_LAYER1( vx )
%UNTITLED4 此处显示有关此函数的摘要
%   此处显示详细说明


% figure()
% plot(vx)
% title('原始信号')

%%%一层小波分解
trajectoryStep = length(vx);

[cA1, cD1] = dwt(vx, 'db1');

%%%系数中构建
A1 = idwt(cA1, [], 'db1', trajectoryStep);
D1 = idwt([], cD1, 'db1', trajectoryStep);

%%%显示近似于细节
% figure()
% title('近似系数与细节系数')
% subplot(1,2,1); plot(A1); title('近似电流信号');
% subplot(1,2,2); plot(D1); title('细节系数');

%%%恢复原始信号
% vx0 = idwt(cA1, cD1, 'db1', trajectoryStep);
% figure()
% plot(vx0)
% title('恢复信号')

% err = max(abs(vx - vx0));
% figure()
% plot(err)
% title('重构误差')

% wname = 'db1';   
% lev = 2;  
% 
% %信号的分解  
% 
% [c, l] = wavedec(vx, lev, wname);  
%   
% %求取阈值  
% sigma = wnoisest(c,l,1);%使用库函数wnoisest提取第一层的细节系数来估算噪声的标准偏差  
% 
% trajectoryStep = length(vx);%整个信号的长度  
% 
% thr = sigma * sqrt(2 * log(trajectoryStep));%最终阈值  
%   
% %全局阈值处理  
% keepapp = 1;%近似系数不作处理  
% vx_Denoise = wdencmp('gbl', c, l, wname, lev, thr, 's', keepapp);  

 

vxDenoise = A1;

end

