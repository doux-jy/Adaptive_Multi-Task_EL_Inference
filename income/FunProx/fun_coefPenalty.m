function [coef_P1, coef_P2] = fun_coefPenalty(TildeB, para)
%calculate the coefficients of the penalty term
min_TildeB = min(TildeB);
w = para.w;

%P1
coef_P1 = zeros(1, para.K);
for mac = 1:para.K
    coef_P1(1,mac) = para.an * min_TildeB^w / TildeB(mac)^w;
    coef_P1(1,mac) = coef_P1(1,mac)^para.expand;
end

%P2
coef_P2 = zeros(para.K);
for mac1 = 1:(para.K-1)
    for mac2 = (mac1+1):para.K
        coef_P2(mac1, mac2) = para.bn * min_TildeB^w / TildeB(mac1)^w / TildeB(mac2)^w;
        coef_P2(mac1, mac2) = coef_P2(mac1, mac2)^para.expand;
    end
end
end