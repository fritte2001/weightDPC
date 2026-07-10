clc
clear all
close all
addpath('C:\Casadi')
import casadi.*
addpath(genpath(fullfile('..','bin')));
addpath(genpath(fullfile('..','binControl')));

%% select-DPC parameters
%% hyper parameters:
% past horizon: param.p
% future horizon: param.f
% weight for g regularization: param.lambdag
% weight for slack regularization: param.sigma
% number of columns: param.selectNr
pvec = [3 4 5 6 7];
fvec = [15 16 17 18 19 20];
lambdagvec = [30 40 50 60 70 80];
lambdasigmavec = [1e3 1e4 1e5 1e6 1e7];
selectNrvec = [100 200 300 400 500 600];
iter = size(pvec,2)*size(fvec,2)*size(lambdagvec,2)*size(lambdasigmavec,2)*size(selectNrvec,2);
%% Store results
results = [];
bestCost = inf;
count = 0;
for p = pvec
    for f = fvec
        for lambdag = lambdagvec
            for sigma = lambdasigmavec
                for selectNr = selectNrvec
                    count = count + 1;
                    disp(['Select-DPC: ', + num2str(count), '/',+ num2str(iter)]);
                    SelectDPCparam.p            = p;
                    SelectDPCparam.f            = f;
                    SelectDPCparam.lambdag      = lambdag;
                    SelectDPCparam.lambdasigma  = sigma;
                    SelectDPCparam.selectNr = selectNr;
                    param = setParam(SelectDPCparam);
                    
                    fprintf('p = %d\n', p);
                    fprintf('f = %d\n', f);
                    fprintf('lambda_g = %.1f\n', lambdag);
                    fprintf('sigma = %.1f\n', sigma);
                    fprintf('Nr columns = %.1f\n', selectNr);
                    fprintf('best cost = %.1f\n', bestCost);
                    %% Initialize system
                    %-------------------------------------------------------------------------
                    leq0 = 1e-6;
                    xp = [leq0;leq0];
                    yp = repmat(leq0,param.p,1);
                    up = repmat(leq0,param.p,1);
                    usol = zeros(param.Nt*param.nu,1);
                    ysol = zeros(param.Nt*param.ny,1);
                    Jsol = zeros(param.Nt,1);
                    gsol = zeros(param.NrCol,param.Nt);
                    uopt = zeros(param.f,1);
                    yopt = zeros(param.f,1);
                    solver = solverSelectDPC(param);
                    for ti = 1:param.Nt-param.f
                        weights = selectColumns(param,[up;uopt;yp;yopt]);
                        [uopt, yopt, gsol(:,ti)] = SelectDPC(solver, param.yref(ti+1:ti+param.f), up, yp, weights, param);
                        usol(ti) = uopt(1);
                        xp = simTanks(usol(ti),xp);
                        ysol(ti) = xp(2);
                        up = [up(param.nu+1:end);usol(ti)];
                        yp = [yp(param.ny+1:end);ysol(ti)];
                        Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
                    end
                    CostSelectDPC = sum(Jsol);
                    fprintf('current cost = %.1f\n', CostSelectDPC);
                    if CostSelectDPC < bestCost
                        bestCost = CostSelectDPC;
                        bestParam.p = p;
                        bestParam.f = f;
                        bestParam.lambdag = lambdag;
                        bestParam.sigma = sigma;
                        bestParam.selectNr = selectNr;
                        fprintf('\nNEW BEST:\n');
                        fprintf('cost = %.4f\n\n', CostSelectDPC);
                    end
                end
            end
        end
    end
end
%% Display best hyperparameters
disp('-----------------------------------')
disp('Best Hyperparameters:')
disp(bestParam)
disp(['Best Cost = ', num2str(bestCost)])