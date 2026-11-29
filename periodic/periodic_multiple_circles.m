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
cparams.tb = 1.0;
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

opts_input = [];
opts_input.sing = 'log';
opts_input.adaptive_correction = true;

Rp = 3;
M = 100; 

opts =[];

[~, ~, lhs, X] = formlhsMat(chnkrs, chnkr1, chnkr2, fkern, skern, M, Rp, opts_input,opts);

[rho, lambda] = eig(lhs);

s2 = diag(lambda);
iid = (s2 > 1e-6);      
spec_E = sort(s2(iid));


nx1 = chnkrs.n(1,:).';

coef = rho\nx1;                         % Coefficient of e_1\cdot\nu in 
                                        % the eigenbasis


N = chnkrs.npt;

R = 1/M.*ones(M, 1); H = ones(N, 1);

xi = -X*rho;
dens = rho + H*(R.'*xi);            % this step is somewhat redudant for 
                                    % eigenvectors we care about as they
                                    % are always orthogonal to R. Keep it
                                    % for consistency.

             
w = chnkrs.wts(:);
xy = reshape(chnkrs.r, 2, []);

measure_wts = (xy.* w.')* dens;        % wts formula integral of (\phi_n (e_1\cdot x) ds, \phi_n (e_2\cdot x) ds)


mom_0 = sum(measure_wts(1,:).'.*coef);
true_ans = pi*rad^2*ninc/(L^2);

abs_err = norm(mom_0 - true_ans);
rel_err = norm(mom_0 - true_ans)/norm(true_ans);


assert(abs_err < 1e-8)
assert(rel_err < 1e-8)