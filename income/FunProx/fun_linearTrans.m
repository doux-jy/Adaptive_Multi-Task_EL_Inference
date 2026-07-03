function [A, Ainv] = fun_linearTrans(index_mtx, para)
%get the full rank transformation matrix and its inverse matrix
K = size(index_mtx, 1) + 1;

%incidence matrix defined by the index matrix (from spanning tree)
inc_mtx = zeros(K - 1, K);
for edge = 1:(K-1)
    inc_mtx(edge, index_mtx(edge, 1)) = 1;
    inc_mtx(edge, index_mtx(edge, 2)) = -1;
end

%add a row vector under the incidence matrix (each element is 1/K)
A = [inc_mtx; ones(1, K) / (K^para.addline)];

%inverse matrix
Ainv = inv(A);
end