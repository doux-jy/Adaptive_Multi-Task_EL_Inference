%add path
currentPath = pwd;
addpath([currentPath, '\FunProx']);

income_creat_data

%parameter for calculation
def_parameter

%define theta
beta = coef{1}+0.001;

%creat data and calculate g(X,theta)
G_cell = fun_gCell(x, y, para, beta);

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


disp(['Calculated statistic is ', num2str(ell)]);
disp('calculated B is')
disp(B)
disp('calculated Lambda are')
disp(Lam)