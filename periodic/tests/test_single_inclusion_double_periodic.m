clear

% same test problem as the one in the paper (quick implementation by
% solving the ELS via least squares) 



chnkr = chunkerfunc(@(t) wormcurv(t, 0.7, 0.15));   % inclusion chunk.
chnkr = refine(chnkr, struct('nover', 1));




cparams = [];
cparams.ta = 0;
cparams.tb = 1;
cparams.ifclosed = false;


chnkr1 = chunkerfunc(@(t) rotateline(t, 0, -0.5), cparams); % cell chnkrs
chnkr1 = chnkr1.reverse();                                  % make sure the normal direction.

chnkr2 = chunkerfunc(@(t) rotateline(t, pi/2, -0.5), cparams);


fkern = @(s,t) chnk.lap2d.kern(s,t, 's');
skern = @(s,t) chnk.lap2d.kern(s,t, 'sprime');

Rp = 1.5;
M = 70; 
opts_input = [];

opts = [];
opts.spec_compute = false;
opts.rect_solve = true;



[lhs,chnkr_img, src_pts] = formlhsMat(chnkr, chnkr1, chnkr2, fkern, skern, M, Rp,opts_input, opts);
                           % form the rectangular lhs

                          
[x1, y1] = meshgrid(-2:2); 
tral1 = [x1(:).'; y1(:).'];  
src_loc = [0; 0];                                         % 5x 5 source location

dkern = @(s,t) chnk.lap2d.kern(s,t, 'd');                   % D kernel
hkern = @(s,t) chnk.lap2d.kern(s, t, 'dprime');             % D' kernel 

src_images = [];

src_images.r = (src_loc + tral1);

src_images.n = [1;0];

rhsvec = hkern(src_images, chnkr);                           

rhs1 = sum(rhsvec, 2);

rhs2 = formCblockrhs(src_loc, dkern, hkern, chnkr1,chnkr2, 2);   % build up the known discrepancies

rhs = [rhs1; rhs2];



lso.RECT = true;

tic
dens = linsolve(lhs, rhs, lso);
%dens = lhs\rhs;
toc



dens1 = dens(1:chnkr.npt); 
coefs = dens((chnkr.npt+1):end);           % extract densities of layer potentials and periodizing part

objcchnkr = merge(chnkr_img);


[xx, yy] = meshgrid(linspace(-.43,.43,10));

targets = [xx(:).'; yy(:).']; 



tic
in = chunkerinterior(objcchnkr, targets) | chunkerinterior(chnkr, targets);
out = ~in;
toc


targs = []; 
targs.r = targets(:, out);

eval_mat = fkern(src_pts, targs); 
periodicsol = eval_mat*coefs;




tic
Dsol = chunkerkerneval(chnkr, fkern, dens1, targets(:,out)); 
toc

for k = 1:length(chnkr_img)
    Dsol = Dsol + chunkerkerneval(chnkr_img(k), fkern, dens1, targets(:,out));
end



sol = Dsol + periodicsol; 

true_sol = dkern(src_images, targs); 

true_sol = sum(true_sol, 2); 

err = sol - true_sol; % should be off by a constant

err = abs(err - err(1));

assert(max(err) <1e-8)               % max absolute error


