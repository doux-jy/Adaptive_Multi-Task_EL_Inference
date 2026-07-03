function G_cell = fun_gCell(Data_cell, para, theta)
%calculate G with K sources (stored in cell)
%theta = para.theta;
K = para.K;
G_cell = cell(1, K);
for mac = 1:K
    G_cell{mac} = fun_gMtx(Data_cell{mac}, theta);
end
end

function G_mtx = fun_gMtx(Data_mtx, theta)
%calculate G in a single machine (stored as a matrix)
%NOTE! change fun_gMtx for different estimating function
[d, n] = size(Data_mtx);
G_mtx = zeros(d, n);
for obs = 1:n
    G_mtx(:, obs) = Data_mtx(:, obs) - theta;
end
end
