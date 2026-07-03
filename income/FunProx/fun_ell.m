function ell_mtx = fun_ell(Lam, G_cell, B)
%calculate the empirical likelihood statistic with given lam and B
K = size(B, 2);
n = size(G_cell{1}, 2);
N = K * n;

%calculate ell
ell_mtx = zeros(1, K);
for mac = 1:K
    ell_mtx(1, mac) = fun_ellSingle(Lam(:, mac), G_cell{mac}, B(:, mac), N);
end
end



function ell_single = fun_ellSingle(lam, G_mtx, b, N)
%empirical likelihood statistic in a single machine (with given lam and b)
temp_mtx = 1 + lam' * (G_mtx - b);
ell_single = 2 * sum(fun_log(temp_mtx, N));
end