function solver = solverWeightSPC(param)
    Hu = haenkel(param.udata,param.l,param.nu);
    Hy = haenkel(param.ydata,param.l,param.ny);
    Up = Hu(1:param.p,:);
    Uf = Hu(param.p+1:end,:);
    Yp = Hy(1:param.p,:);
    Yf = Hy(param.p+1:end,:);
    
    p       = casadi.SX.sym('p',2*param.p+param.f + param.Tdata-param.l+1,1); % up;yp;yref;weights
    uf      = casadi.SX.sym('uf',param.f,1);
    yf      = casadi.SX.sym('yf',param.f,1);

    Lambda = diag(p(2*param.p+param.f+1:end));
    q       = yf - Yf*inv(Lambda)*[Up;Yp;Uf]'*inv([Up;Yp;Uf]*inv(Lambda)*[Up;Yp;Uf]')*[p(1:param.p);p(param.p+1:2*param.p);uf]; % equality constraint

    J       = (yf-p(2*param.p+1:2*param.p+param.f))'*param.Q*(yf-p(2*param.p+1:2*param.p+param.f)) + uf'*param.R*uf;
    X       = [uf;yf];
    prob    = struct('f', J, 'x', X, 'g', q,'p',p);
    solver  = casadi.nlpsol('solver', 'ipopt', prob,param.opts);
end