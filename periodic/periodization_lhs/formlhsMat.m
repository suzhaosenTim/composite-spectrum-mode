function [lhs,varargout] = formlhsMat(chnkrs, chnkr1, chnkr2, kern1, kern2, M, Rp, opts_input,opts)

% function to assemble the left-hand-side of the periodizing scheme. 
% input: 
% chnkrs (inclusion chnkr)
% chnkr1 & chnkr2 (chnkr for unit cells, see formCblockmat.m &
%                   generatePeriodiz.m)
% kern1 & kern2 (same as kern1 and kern2 in formCblockmat.m)
% M: pxy pts
% Rp: pxy circle radius
% opts_input: same optional input for chunkermat

% Optional input (Used to assemble the different lhs)
%       high_contrast: assemble the one corresponds to interior Neumann problem
%                      lhs.
%       rect_solve:    assemble the vanilla rectangular system for least
%                      square solve.
%
%       spec_compute:  assemble the Schur-Complement of the augmented
%                      square system. (without correcting the conditioning) 
%                      This is the defalut so we can compute spectrum of:
%                      Id/2 + S_{per}' directly.

%       (Needs to implement lhs for the corrected conditioned lhs and the
%       ones for computing effective-permittivity)


if nargin < 9
    opts = [];
end

high_contrast = false;
rect_solve = false;
spec_compute = true;
effec_compute = false;

if isfield(opts, 'high_contrast')
   high_contrast =  opts.high_contrast;
   s = opts.s;
end

if isfield(opts, 'rect_solve')
   rect_solve =  opts.rect_solve;
end

if isfield(opts, 'spec_compute')
   spec_compute =  opts.spec_compute;
end

if isfield(opts, 'effec_compute')
   effec_compute =  opts.effec_compute;
   s = opts.s;
end


mat1 = chunkermat(chnkrs, kern2, opts_input);

[x, y] = meshgrid(-1:1); 
tral = [x(:).'; y(:).']; 
tral = [tral(:,1:4), tral(:,6:end)];

chnkrs_img = sumSrccopies(chnkrs, tral);

vals = 0;
for k = 1:numel(chnkrs_img)
    vals = vals + chunkerkernevalmat(chnkrs,kern2, chnkrs_img(k));
end


j = 0:(M-1);
src_pts = [];
src_pts.r = Rp.*[cos(2*pi*j./(M)); sin(2*pi*j./(M))];              % pxypts used to form block B



Bmat = kern2(src_pts, chnkrs);

ctr = [0;0];
[~,Cmat] = formCblockmat(chnkrs,ctr, kern1, kern2, chnkr1, chnkr2);

Qmat = generatePeriodiz(chnkr1, chnkr2, M, Rp);


if spec_compute

    A_block = 0.5.*eye(chnkrs.npt) + mat1 + vals;
    N = chnkrs.npt;
    R = 1/M.*ones(M, 1); H = ones(N, 1);
    B = Bmat + A_block*H*R.';

    Q = Qmat + Cmat*H*R.';

    X = Q\Cmat;
    varargout{1} = X;

    lhs = A_block - B*X;

end

if effec_compute
    A_block = (s-0.5).*eye(chnkrs.npt) + mat1 + vals;
    N = chnkrs.npt;
    R = 1/M.*ones(M, 1); H = ones(N, 1);

    Q = Qmat + Cmat*H*R.';

    X = Q\Cmat;
    varargout{1} = Bmat;
    varargout{2} = Q;

    lhs = A_block - Bmat*X;

end


if rect_solve
    Aself = -0.5.*eye(chnkrs.npt) + mat1;                                 
    Amat = Aself + vals;
    lhs = [Amat Bmat; 
           Cmat Qmat]; 

    varargout{1} = chnkrs_img;
    varargout{2} = src_pts;
end

if high_contrast
    stb = stb_multiple(chnkr_int);

    Aself = (0.5-s).*eye(chnkrs.npt) + mat1 + stb ;
    Amat = Aself + vals;
    lhs = [Amat Bmat; 
           Cmat Qmat];
end






