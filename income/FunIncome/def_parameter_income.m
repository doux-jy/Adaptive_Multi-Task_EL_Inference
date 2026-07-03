% Set parameters
a1 = 1;
a2 = 10;
para.n = 3000; % sample size
para.K = 6; % number of tasks
para.N = para.n * para.K; % total sample size
para.w = 3; % common gamma coefficient
para.an = a1 * para.n^(5/4); % tuning parameter for the first penalty
para.bn = a2 * para.n^(-1/2); % tuning parameter for the second penalty
para.expand = 1;

% Proximal algorithm parameters
%para.isAcc = false; % whether to use accelerated algorithm (finally decided not to use)
para.inistep_b = 0.0001; % initial step size
para.inistep_lam = 0.00018;
para.maxiter = 1000; % maximum number of iterations
para.lamshrink = 1; % shrinkage coefficient for lambda update iter^(-lamshrink)
para.bshrink = 1; % shrinkage coefficient for b update iter^(-bshrink)
para.addline = 0.4; % coefficient added to the last row of the linear transformation matrix
