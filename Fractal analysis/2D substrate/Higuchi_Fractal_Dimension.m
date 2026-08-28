function [HFD] = Higuchi_Fractal_Dimension(x,y,K)
%UNTITLED 此处显示有关此函数的摘要
%   此处显示详细说明

k = 1:1:K;

N = length(x);


L_k = zeros(1,K);

for k = 1:K
    L_m_k = 0;

    for m = 1:k

        L_m_k_temp = 0;

        for i = 1:floor((N-m)/k)

            % xy1 = [x(1,m+i*k), y(1,m+i*k)]
            % 
            % xy2 = [x(1,m+(i-1)*k), y(1,m+(i-1)*k)]

            L_m_k_temp = L_m_k_temp + norm([x(1,m+i*k), y(1,m+i*k)] - [x(1,m+(i-1)*k), y(1,m+(i-1)*k)]);

        end

        L_m_k = L_m_k + (1/k)*L_m_k_temp*((N-1)/k)/floor((N-m)/k);

    end

    L_k(1,k) = L_m_k/k;

end

k = 1:1:K;

log_y = log(L_k);
log_x = log(1./k);

log_p = polyfit(log_x,log_y,1);
HFD = log_p(1);



end