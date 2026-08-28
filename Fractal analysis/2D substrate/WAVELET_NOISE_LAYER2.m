function [ vxDenoise ] = WAVELET_NOISE_LAYER2( vx )
%UNTITLED4 此处显示有关此函数的摘要
%   此处显示详细说明

%trajectoryStep = length(vx);

%%获得分层阈值%%
% vx = normrnd(0,1,1,1000);
% [C,L] = wavedec(vx, 2, 'db9');%%分解层数
% [thr1, nkeep] = wdcbm(C, L, 3);
% %%利用分层阈值进行去噪%%
% vxDenoise = wdencmp('lvd', C, L, 'db9', 2, thr1, 's');%%分解层数
% plot(vx,'b');
% hold on;
% plot(vxDenoise,'b');


% 
[C, L] = wavedec(vx, 2, 'db1'); %s为含噪信号，3为小波分解层数，db1为采用的小波基
%获取信号默认值
[thr, sorh, keepapp] = ddencmp('den', 'wv', vx);
%参数den代表去噪，wv代表小波，s代表含有噪声的信号
%实现去噪过程
vxDenoise = wdencmp('gbl', C, L, 'db1', 2, thr, sorh, keepapp);
%参数gbl表示采用全局去噪     


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% vx = normrnd(0,1,1,1000);
% [c,l]=wavedec(vx,1,'db1'); %s为含噪信号，3为小波分解层数，db1为采用的小波基
% %获取信号默认值
% [thr,sorh,keepapp]=ddencmp('den','wv',vx);
% %参数den代表去噪，wv代表小波，s代表含有噪声的信号
% %实现去噪过程
% vxDenoise=wdencmp('gbl',c,l,'db1',1,thr,sorh,keepapp);
% %参数gbl表示采用全局去噪  
% % vxDenoise = wdencmp('lvd', c, l, 'db1', 1, thr1, 's');
% % 
% plot(vx, 'b');
% hold on;
% plot(vxDenoise,'r')
end


% 1. yd=wden(y,'heursure','s','one',3,'sym5');
% 2.%%获得全局阈值程序%%
% 
%     [thr,sorh,keepapp]=ddencmp('den','wp',y);
% 
% %%利用全局阈值进行去噪%%
% 
%      yd=wdencmp(‘gbl',y,'sym4',4,thr,sorh,keepapp);
% 3.%%获得分层阈值%%
% 
%     [c,l]=wavedec(y,4,'sym4');
% 
%     [thr1,nkeep]=wdcbm(c,l,4)
% 
% %%利用分层阈值进行去噪%%
% 
%      yd=wdencmp('lvd',c,l,'sym4',4,thr1,'s');
%      
%      
% 4.%对含噪信号s进行3层小波分解

