% Set parameters
a1 = 0.01;
a2 = 0.01;
para.n = 1000; % sample size
para.K = 9; % number of tasks
para.N = para.n * para.K; % total sample size
para.w = 3; % common gamma coefficient
para.an = a1 * para.n^(5/4); % tuning parameter for the first penalty
para.bn = a2 * para.n^(-1/2); % tuning parameter for the second penalty
para.expand = 4;

% Sample parameters
para.seed = 11; % random seed for data generation
para.d = 4; % data dimension
rng(para.seed)
para.beta = [0,0,0,1; 0,0,1,0; 0,1,0,0; 1,0,0,0; 0,1,1,1; 1,0,1,1; 1,1,0,1; 1,1,1,0; 1,1,1,1]'; % true parameters
% para.sigma = eye(para.d); % covariance matrix

% Test parameters
%para.theta = para.mu(:,1);

% Proximal algorithm parameters
%para.isAcc = false; % whether to use accelerated algorithm (finally decided not to use)
para.inistep_b = 0.0005; % initial step size
para.inistep_lam = 0.0005;
para.maxiter = 1000; % maximum number of iterations
para.lamshrink = 0.6; % shrinkage coefficient for lambda update iter^(-lamshrink)
para.bshrink = 0.6; % shrinkage coefficient for b update iter^(-bshrink)
para.addline = 0.5; % coefficient added to the last row of the linear transformation matrix



