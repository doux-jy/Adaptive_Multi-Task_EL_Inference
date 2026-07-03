function G_cell = fun_gIncome(x_cell, y_cell, para, beta)
%calculate G with K sources (stored in cell)
%theta = para.theta;
K = para.K;
G_cell = cell(1, K);
for mac = 1:K
    G_cell{mac} = fun_gMtx(x_cell{mac}', y_cell{mac}', beta);
end
end

function G_mtx = fun_gMtx(x, y, beta)
%calculate G in a single machine (stored as a matrix)
%NOTE! change fun_gMtx for different estimating function
n = size(x,2);
x = [ones(1,n);x];
temp = 1 + exp(-beta'*x);
G_mtx = x .* (y - 1./temp);
end
