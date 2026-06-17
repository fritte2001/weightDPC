function [uopt,yopt, gopt] = DeePC(solver, up, yp, yref, param)
    lbu     = [-inf*ones(param.Tdata-param.l+1,1); param.umin*ones(param.f*param.nu,1); param.ymin*ones(param.f*param.ny,1);-inf*ones(param.p,1)];  % constraints on [g', uf', yf']
    ubu     = [inf*ones(param.Tdata-param.l+1,1);   param.umax*ones(param.f*param.nu,1);  param.ymax*ones(param.f*param.ny,1);inf*ones(param.p,1)];
    lbg     = [zeros((param.nu+param.ny)*(param.f+param.p),1)];  % constraints on [H*g-uypf]
    ubg     = [zeros((param.nu+param.ny)*(param.f+param.p),1)];
 
    X0 = zeros(param.Tdata-param.l+1+param.f*param.nu+param.f*param.ny+param.p,1);
    output  = solver('x0', X0, 'lbx', lbu, 'ubx', ubu,'lbg', lbg, 'ubg', ubg,'p',[up;yp;yref]);

    Xopt    = full(output.x);
    gopt    = Xopt(1:end-(param.nu+param.ny)*param.f-param.p);
    uopt    = Xopt(end-(param.nu+param.ny)*param.f+1-param.p:end-param.ny*param.f-param.p);
    yopt    = Xopt(end-param.ny*param.f+1-param.p:end-param.p);
end