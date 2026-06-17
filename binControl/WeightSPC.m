function [uopt,yopt, gopt] = WeightSPC(solver, yref, up, yp, weights, param)
    lbu     = [param.umin*ones(param.f,1); param.ymin*ones(param.f,1)];  % [g;uf;yf;sigma]
    ubu     = [param.umax*ones(param.f,1);  param.ymax*ones(param.f,1)];
    lbg     = [zeros(param.f,1)];
    ubg     = [zeros(param.f,1)];
 
    X0 = zeros(2*param.f,1);
    output  = solver('x0', X0, 'lbx', lbu, 'ubx', ubu,'lbg', lbg, 'ubg', ubg,'p',[up;yp;yref;weights]);
    
    Xopt    = full(output.x);
    uopt    = Xopt(1:param.f);
    yopt    = Xopt(param.f+1:end);
end