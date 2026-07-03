function [ell_real, lam_real, index_real] = fun_oracle(mu, theta, G_cell)
%calculate the oracle value for ell, lambda, and index

%index in oracle manner
diff_mtx = mu - theta;
index_real = find(sum(diff_mtx ~= 0, 1) == 0);
real_num = size(index_real, 2);

%put homogeneous data together
total_cell = cell(1, real_num);
for index = 1:real_num
    total_cell{index} = G_cell{index_real(1,index)};
end
real_G = cell2mat(total_cell);

%calculate lambda and ell
fun_liu = @(lam) - 2 * sum(fun_log(1 + lam' * real_G, size(real_G,2)));
lam_0 = 0 * theta;
options = optimset('Display','off');
[lam_real, fval] = fminunc(fun_liu, lam_0, options);
ell_real = -fval;
end

