function polariz = compute_polar_func(chnkrs, epsi, a, b, pts)



fkern = @(s,t) chnk.lap2d.kern(s,t,'sprime');

opts = []; 
opts.sing = 'log';
opts.adaptive_correction= true; % use adaptive quadrature to handle near touching panels.

sysmat = chunkermat(chnkrs, fkern, opts);



s = linspace(a,b, pts) ;

polariz_y = zeros(1, length(s));

x2 = chnkrs.r(2,:);
for i = 1:length(s)
    s1 = s(i) + epsi*1i;
    lhs = (s1- 0.5).*eye(chnkrs.npt) - sysmat;
    rhs2 = s1*chnkrs.n(2,:).';
    rho2 = lhs\rhs2;    
    polariz_y(i) = -(chnkrs.wts(:).')*(rho2.*x2.')/s1;
end

polariz = polariz_y;
end