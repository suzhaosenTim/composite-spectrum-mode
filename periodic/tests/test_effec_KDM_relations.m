clear

iseed = 8675309;
rng(iseed,'twister');


L = 1.0;
rad = 0.07;
ninc = 16;

[~, ~, chnkrorg] = rand_circles(L, rad, ninc);

chnkrs = chnkrorg.move([], [-0.4;-0.4]);


cparams = [];
cparams.ta = 0;
cparams.tb = 1;
cparams.ifclosed = false;

start = tic; 
chnkr1 = chunkerfunc(@(t) rotateline(t, 0, -0.5), cparams); % cell chnkrs
chnkr1 = chnkr1.reverse();                                  
% make sure the normal direction aligned with the convention.
chnkr2 = chunkerfunc(@(t) rotateline(t, pi/2, -0.5), cparams);
t2 = toc(start);
fprintf('%5.2e s : time to build cells\n',t2)

% kernels
fkern = @(s,t) chnk.lap2d.kern(s,t, 's');
skern = @(s,t) chnk.lap2d.kern(s,t, 'sprime');

opts_i = [];
opts_i.sing = 'log';
opts_i.adaptive_correction = true;


h = 0.8; s = 1/(1-h);

h2 = 1/h; s2 = 1/(1-h2);

opts = [];
opts.spec_compute = false;
opts.effec_compute = true;
opts.s = s;

opts2 = [];
opts2.spec_compute = false;
opts2.effec_compute = true;
opts2.s = s2;

Rp = 3;
M = 100; 


[lhs, Bmat, Q] = formlhsMat(chnkrs, chnkr1, chnkr2, fkern, skern, M, Rp, opts_i,opts);

[lhs2] = formlhsMat(chnkrs, chnkr1, chnkr2, fkern, skern, M, Rp, opts_i,opts2);


rhs = s.*[ones(chnkr1.npt, 1);                                
        zeros(chnkr1.npt, 1);
        zeros(chnkr1.npt, 1);
        zeros(chnkr1.npt, 1)];

rhs2 = s.*[zeros(chnkr1.npt, 1);                                
        zeros(chnkr1.npt, 1);
        ones(chnkr1.npt, 1);
        zeros(chnkr1.npt, 1)];

rhs3 = s2.*[ones(chnkr1.npt, 1);                                
        zeros(chnkr1.npt, 1);
        zeros(chnkr1.npt, 1);
        zeros(chnkr1.npt, 1)];

rhs4 =  s2.*[zeros(chnkr1.npt, 1);                                
        zeros(chnkr1.npt, 1);
        ones(chnkr1.npt, 1);
        zeros(chnkr1.npt, 1)];

rhs_h_1 = -Bmat*(Q\rhs);
rhs_h_2 = -Bmat*(Q\rhs2);

rhs_h2_1 = -Bmat*(Q\rhs3);
rhs_h2_2 = -Bmat*(Q\rhs4);

rho1 = lhs\rhs_h_1;
rho2 = lhs\rhs_h_2;

rho3 = lhs2\rhs_h2_1;
rho4 = lhs2\rhs_h2_2;

x1 = chnkrs.r(1,:);
x2 = chnkrs.r(2,:);

w = chnkrs.wts(:);

effec12 = -(x2.*w.')*rho1/s;
effec21 = -(x1.*w.')*rho2/s;

effec_2_12 = - (x2.*w.')*rho3/s2;
effec_2_21 = - (x1.*w.')*rho4/s2;

effec_2_11 = 1 - (x1.*w.')*rho3/s2;
effec_2_22 = 1 - (x2.*w.')*rho4/s2;



% check Keller-Dykhne-Menedelson relations


effec_2 = [effec_2_11, effec_2_12;
           effec_2_21, effec_2_22];

effec_inv = effec_2\eye(2);


err1 = norm(effec_inv(1,2) - (-effec12));
err2 = norm(-effec_inv(2,1 ) - effec21 );

assert(err1<1e-8)
assert(err2<1e-8)










