%add path
currentPath = pwd;
addpath([currentPath, '\FunProx']);

%parameter for calculation
def_parameter

%define theta
theta = para.mu(:, 2);

%creat data and calculate g(X,theta)
Data_cell = fun_CreatData(para, para.seed);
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
tic
[Lam, B] = fun_amel(coef_Ptrans, coef_P1, Ainv, G_cell, iniB, para);
toc

%empirical likelihood statistic with given Lam and B
ell_mtx = fun_ell(Lam, G_cell, B);
ell = sum(ell_mtx);

%calculate the oracle value
[ell_real, lam_real, index_real] = fun_oracle(para.mu, theta, G_cell);

disp(['Calculated statistic is ', num2str(ell), ', and oracle statistic is ', num2str(ell_real)]);
disp('real index is')
disp(index_real)
disp('calculated B is')
disp(B)
disp('real lambda and calculated Lambda are')
disp([lam_real, nan*lam_real, Lam])