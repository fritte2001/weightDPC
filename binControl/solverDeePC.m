function solver = solverDeePC(param)
    Hu = haenkel(param.udata,param.l,param.nu);
    Hy = haenkel(param.ydata,param.l,param.ny);
    H = [Hu;Hy];
    
    p       = casadi.SX.sym('p',param.p*(param.nu+param.ny)+param.ny*param.f,1); % parameters given into the optimization problem: up, yp
    uf      = casadi.SX.sym('uf',param.f*param.nu,1);
    yf      = casadi.SX.sym('yf',param.f*param.ny,1);
    g       = casadi.SX.sym('g',param.Tdata-param.l+1,1);
    sigma   = casadi.SX.sym('sigma',param.p,1);

    q       = H*g - [p(1:param.p*param.nu);uf;p(param.p*param.nu+1:(param.nu+param.ny)*param.p)+sigma;yf]; % equality constraint
    
    J       = (yf-p(end-param.f+1:end))'*param.Q*(yf-p(end-param.f+1:end)) + uf'*param.R*uf + param.lambdag*(g'*g) + param.lambdasigma*sigma'*sigma;
    X       = [g;uf;yf;sigma];
    prob    = struct('f', J, 'x', X, 'g', q,'p',p);
    solver  = casadi.nlpsol('solver', 'ipopt', prob,param.opts);
end