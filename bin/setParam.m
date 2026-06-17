function param = setParam(setting)
    param.p = setting.p;
    param.f = setting.f;

    if isfield(setting, 'lambdag')
    param.lambdag = setting.lambdag;
    else
        param.lambdag = 0;
    end
    
    if isfield(setting, 'lambdasigma')
        param.lambdasigma = setting.lambdasigma;
    else
        param.lambdasigma = 0;
    end

    if isfield(setting, 'selectNr')
        param.selectNr = setting.selectNr;
    else
        param.selectNr = 0;
    end

    if isfield(setting, 'LambdaWeight')
        param.LambdaWeight = setting.LambdaWeight;
    else
        param.LambdaWeight = 0;
    end

    if isfield(setting, 'gWeight')
        param.gWeight = setting.gWeight;
    else
        param.gWeight = 0;
    end

    load('IOData.mat');
    param.udata = udata(1:1000);
    param.ydata = ydata(1:1000);
    param.l                       = param.p+param.f; % number of columns in the data equation
    param.nu                      = 1;
    param.ny                      = 1;
    param.ymin                    = 0;
    param.ymax                    = 100;
    param.umin                    = 0;
    param.umax                    = 22;
    param.Tdata                   = length(param.udata)/param.nu;
    param.opts.ipopt = struct('print_level',0, ...
        'nlp_scaling_method','gradient-based', ...
        'tol',1e-6, ...
        'warm_start_init_point','yes', ...
        'jac_c_constant','yes', ...
        'jac_d_constant','yes', ...
        'hessian_constant','yes', ...
        'mehrotra_algorithm','yes', ...
        'max_iter',100);
    param.opts.print_time       = 0;
    param.h                     = 1; % sample rate
    param.L                     = 100*param.h;  % final time simulation
    
    param.NrCol                   = param.Tdata-param.l+1;
    param.Q                       = 1e1*eye(param.f);
    param.R                       = 1e-5*eye(param.f);

    param.t                     = 0:param.h:(param.L+param.f*param.h);      % initial time vector
    param.Nt                    = length(param.t);      % Total simulation time steps

    %% Reference output
    param.yref = zeros(param.Nt,1);
    for i=18:40
        param.yref(i) = 10 - 10*exp(-0.5*(i-18));
    end
    for i=41:(param.Nt)
        param.yref(i) = 5*sin(2*pi*i/40)+10;
    end
end