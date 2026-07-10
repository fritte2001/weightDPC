clc
clear all
close all
addpath('C:\Casadi')
import casadi.*
addpath(genpath(fullfile('..','bin')));
addpath(genpath(fullfile('..','binControl')));

blueRGB = [100 143 255]/255;
redRGB = [220 38 127]/255;
yellowRGB = [255 176 0]/255;
orangeRGB = [254 97 0]/255;

%% DeePC parameters
%% hyper parameters:
% past horizon: param.p
% future horizon: param.f
% weight for g regularization: param.lambdag
% weight for slack regularization: param.sigma
pvec = [3 4 5 6 7];
fvec = [15 16 17 18 19 20];
lambdagvec = [30 40 50 60 70 80 90 100];
lambdasigmavec = [1e3 1e4 1e5 1e6 1e7];
iter = size(pvec,2)*size(fvec,2)*size(lambdagvec,2)*size(lambdasigmavec,2);
%% Store results
results = [];
bestCost = inf;
count = 0;
for p = pvec
    for f = fvec
        for lambdag = lambdagvec
            for sigma = lambdasigmavec
                count = count + 1;
                disp(['DeePC: ', + num2str(count), '/',+ num2str(iter)])
                DeePCparam.p            = p;
                DeePCparam.f            = f;
                DeePCparam.lambdag      = lambdag;
                DeePCparam.lambdasigma  = sigma;
                param = setParam(DeePCparam);
                fprintf('p = %d\n', p);
                fprintf('f = %d\n', f);
                fprintf('lambda_g = %.1f\n', lambdag);
                fprintf('sigma = %.1f\n', sigma);
                fprintf('best cost = %.1f\n', bestCost);
                %% Initialize system
                %-------------------------------------------------------------------------
                leq0 = 1e-6;
                xinit = [leq0;leq0];
                uinit = repmat(leq0,param.p,1);
                yinit = repmat(leq0,param.p,1);
                yp = yinit;
                up = uinit;
                xp = xinit;
                usol = zeros(param.Nt*param.nu,1);
                ysol = zeros(param.Nt*param.ny,1);
                Jsol = zeros(param.Nt,1);
                solver = solverDeePC(param);
                for ti = 1:param.Nt-param.f
                    [uopt, yopt, gopt] = DeePC(solver,up,yp,param.yref(ti+1:ti+param.f),param);
                    usol(ti) = uopt(1);
                    xp = simTanks(usol(ti),xp);
                    ysol(ti) = xp(2);
                    
                    up = [up(param.nu+1:end);usol(ti)];
                    yp = [yp(param.ny+1:end);ysol(ti)];
                    Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
                end
                CostDeePC = sum(Jsol);
                fprintf('current cost = %.1f\n', CostDeePC);
                if CostDeePC < bestCost
                    bestCost = CostDeePC;
                    bestParam.p = p;
                    bestParam.f = f;
                    bestParam.lambdag = lambdag;
                    bestParam.sigma = sigma;
                    fprintf('\nNEW BEST:\n');
                    fprintf('cost = %.4f\n\n', CostDeePC);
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