%add path
currentPath = pwd;
addpath([currentPath, '\FunProx']);
addpath([currentPath, '\FunLogistic']);
addpath([currentPath, '\Para']);

%parameter for calculation
para3_2

test_theta = [ones(2,3); zeros(1,1), ones(1,2); zeros(1,2), ones(1,1)];

num_test = size(test_theta, 2);

num_rep = 1000;

result_ell = zeros(num_rep, num_test);
result_oracle = zeros(num_rep, num_test);

parfor rep = 1:num_rep
    
    seed = 43 * rep;
    
    Data_cell = fun_CreatLogistic(para, seed);
    
    for i = 1:num_test
        test_beta = test_theta(:, i);
        
        G_cell = fun_gLogistic(Data_cell, para, test_beta);
        
        %initial information of B (defined by tilde_B)
        [TildeB, iniB] = fun_inforB(G_cell);
        
        %coefficient of the penalty term
        [coef_P1, coef_P2] = fun_coefPenalty(TildeB, para);
        
        %simplify the penalty structure of the fused term (by a minimum spanning
        %tree) and update the penalty structure
        Tree = fun_tree(iniB);
        [coef_P2, index_mtx] = fun_newStru(coef_P2, Tree);
        
        %transformation matrix and its inverse matrix
        [A, Ainv] = fun_linearTrans(index_mtx, para);
        
        %coefficients before delta
        coef_Ptrans = fun_coefTrans(index_mtx, coef_P2);
        
        %proximal gradient update alternately and record the time
        [Lam, B] = fun_amel(coef_Ptrans, coef_P1, Ainv, G_cell, iniB, para);
        
        %empirical likelihood statistic with given Lam and B
        ell_mtx = fun_ell(Lam, G_cell, B);
        ell = sum(ell_mtx);
        
        result_ell(rep, i) = ell;
        
        
        [ell_real, lam_real, index_real] = fun_oracle(para.beta, test_beta, G_cell);
        result_oracle(rep, i) = ell_real;

    end
end

% result_ell
% result_oracle

threshold = chi2inv(0.95, 4);
cover_amel = (result_ell < threshold) .* (result_ell > -0.1);
cover_oracle = (result_oracle < threshold) .* (result_oracle > 0);

sum(cover_amel, 1)/num_rep
sum(cover_oracle, 1)/num_rep