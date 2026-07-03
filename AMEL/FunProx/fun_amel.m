function [Lam_mtx, B] = fun_amel(Pen, coef_P1, Ainv, G_cell, iniB, para)
%update delta and B alternately by proximal gradient method without
%accelerating
lamshrink = para.lamshrink;
bshrink = para.bshrink;
inistep_b = para.inistep_b;
inistep_lam = para.inistep_lam;
[r, K] = size(iniB);

%initial matrix
Delta_mtx = zeros(r, K);
B = iniB;
Lam_mtx = zeros(r, K);
for iter = 1:para.maxiter
    %record B in last iteration
    B_old = B;
    
    %update B by proximal gradient (one step update)
    step_b = inistep_b * iter^(-bshrink);
    Grad_mtx_b = fun_Gradmtx_b(Lam_mtx, G_cell, B);
    for mac = 1:K
        vector_mac = B(:, mac) - step_b * Grad_mtx_b(:, mac);
        B(:, mac) = fun_prox(vector_mac, step_b, coef_P1(1, mac));
    end
    
    %record delta in last iteration
    Delta_old = Delta_mtx;
    
    %update delta by proximal gradient (one step update)
    step_lam = inistep_lam * iter^(-lamshrink);
    Grad_mtx_delta = fun_Gradmtx_delta(Delta_mtx, Ainv, G_cell, B);
    for s = 1:K
        vector_s = Delta_mtx(:, s) - step_lam * Grad_mtx_delta(:, s);
        Delta_mtx(:, s) = fun_prox(vector_s, step_lam, Pen(1, s));
    end
    
    %calculate lambda by delta and transformation matrix
    for mac = 1:K
        Lam_mtx(:, mac) = sum(Ainv(mac, :) .* Delta_mtx, 2);
    end
    
    %check stop criterion
    diff1 = norm(B - B_old, "fro");
    diff2 = norm(Delta_mtx - Delta_old, "fro");
    if diff1 <= 1e-4 && diff2 <= 1e-4
        break;
    end
    if isnan(diff1) && isnan(diff2)
        %disp('Calculation error (NAN)');
        break;
    end
end
end



function Grad_mtx = fun_Gradmtx_b(Lam_mtx, G_cell, B)
%calculate the gradient matrix of B
[r, K] = size(B);
N = K * size(G_cell{1}, 2);

%calculation
Grad_mtx = zeros(r, K);
for mac = 1:K
    lam = Lam_mtx(:, mac);
    Y_mtx = G_cell{mac} - B(:, mac);
    Grad_mtx(:, mac) = -2 * lam * sum(fun_diff_log((1 + lam' * Y_mtx), N));
end
end



function Grad_mtx = fun_Gradmtx_delta(Delta_mtx, Ainv, G_cell, B)
%calculate the gradient matrix of delta
[r, K] = size(B);
N = K * size(G_cell{1}, 2);

%initial values
Grad_mtx = zeros(r, K);
Lam_mtx = zeros(r, K);
for mac = 1:K
    Lam_mtx(:, mac) = sum(Ainv(mac, :) .* Delta_mtx, 2);
end

%calculation (according to the expansion of lambda)
for s = 1:K
    grad_s = zeros(r, 1);
    for mac = 1:K
        c_is = Ainv(mac, s);
        Y = G_cell{mac} - B(:, mac);
        temp_mtx = c_is * Y .* fun_diff_log(1 + Lam_mtx(:, mac)' * Y, N);
        grad_s = grad_s - 2 * sum(temp_mtx, 2);
    end
    Grad_mtx(:, s) = grad_s;
end
end



function value = fun_diff_log(matrix, N)
%derivative of the surrogate log function
location = matrix < 1/N;
value = 1./matrix;
value(location) = 2 * N - N^2 * matrix(location);
end