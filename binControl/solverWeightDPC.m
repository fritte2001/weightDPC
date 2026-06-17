function solver = solverWeightDPC(param)
    Hu = haenkel(param.udata,param.l,param.nu);
    Hy = haenkel(param.ydata,param.l,param.ny);
    H = [Hu;Hy];
    
    p       = casadi.SX.sym('p',2*param.p+param.f + param.Tdata-param.l+1,1); % up;yp;yref;weights
    uf      = casadi.SX.sym('uf',param.f,1);
    yf      = casadi.SX.sym('yf',param.f,1);
    g       = casadi.SX.sym('g',param.NrCol,1);
    sigma   = casadi.SX.sym('sigma',param.p,1);

    q       = H*g - [p(1:param.p*param.nu);uf;p(param.p*param.nu+1:(param.nu+param.ny)*param.p)+sigma;yf]; % equality constraint

    Lambda = diag(p(2*param.p+param.f+1:end));
    J       = (yf-p(2*param.p+1:2*param.p+param.f))'*param.Q*(yf-p(2*param.p+1:2*param.p+param.f)) + uf'*param.R*uf + (g'*Lambda*g) + param.lambdasigma*sigma'*sigma;
    X       = [g;uf;yf;sigma];
    prob    = struct('f', J, 'x', X, 'g', q,'p',p);
    solver  = casadi.nlpsol('solver', 'ipopt', prob,param.opts);
end