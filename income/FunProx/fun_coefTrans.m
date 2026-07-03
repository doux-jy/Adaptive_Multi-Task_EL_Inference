function coef_Ptrans = fun_coefTrans(index_mtx, coef_P2)
%calculate the coefficients of delta (difference between lambda)
K = size(coef_P2, 1);

coef_Ptrans = zeros(1, K);
for edge = 1:(K-1)
    coef_Ptrans(1, edge) = coef_P2(index_mtx(edge, 1), index_mtx(edge, 2));
end
end