%add path
currentPath = pwd;
addpath([currentPath, '\FunProx']);
addpath([currentPath, '\Para']);

%parameter for calculation
para1_2

num_rep = 1000;

test_theta = [0.8:0.002:1.2, 2.8:0.002:3.2, 4.8:0.02:5.2];
len = length(test_theta);

result_ell = zeros(num_rep, len);

parfor rep = 1:num_rep
    
    seed = 17 * rep;
    
    %creat data and calculate g(X,theta)
    Data_cell = fun_CreatData(para, seed);
    
    for i = 1:len
        theta = test_theta(1, i);
        
        G_cell = fun_gCell(Data_cell, para, theta);
        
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
    end
end

threshold = chi2inv(0.95, 1);

mtx_cover = (result_ell > -0.1) .* (result_ell < threshold);
rate = sum(mtx_cover, 1) / num_rep;
plot(test_theta, 1 - rate);