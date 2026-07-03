function G_cell = fun_gLogistic(Data_cell, para, beta_test)
%calculate G with K sources (stored in cell)
%theta = para.theta;
K = para.K;
G_cell = cell(1, K);
for mac = 1:K
    G_cell{mac} = fun_gMtx(Data_cell{mac}, beta_test);
end
end

function G_mtx = fun_gMtx(Data_mtx, beta_test)
%calculate G in a single machine (stored as a matrix)
%NOTE! change fun_gMtx for different estimating function
Y = Data_mtx(1, :);
X = Data_mtx;
X(1,:) = [];
Temp = 1 + exp(-beta_test' * X);
G_mtx = X .* (Y - 1./Temp);
end
