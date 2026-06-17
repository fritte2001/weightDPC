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

% Select DeePC parameter
SelectDeePCparam.p            = 4;
SelectDeePCparam.f            = 17;
SelectDeePCparam.lambdag      = 300;
SelectDeePCparam.lambdasigma  = 1e7;
SelectDeePCparam.selectNr     = 600;
param = setParam(SelectDeePCparam);

pvec = 3:6;
fvec = 13:18;
lambdagvec = [200 300 400];
lambdasigmavec = [1e5 1e6 1e7];
selectNrvec = [300 400 500 600];

%% Store results
results = [];
bestCost = inf;
count = 0
for p = pvec
    for f = fvec
        for lambdag = lambdagvec
            for sigma = lambdasigmavec
                for selectNr = selectNrvec
                    count = count + 1
                    SelectDeePCparam.p            = p;
                    SelectDeePCparam.f            = f;
                    SelectDeePCparam.lambdag      = lambdag;
                    SelectDeePCparam.lambdasigma  = sigma;
                    SelectDeePCparam.selectNr = selectNr;
                    param = setParam(SelectDeePCparam);
                    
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
                    yp = repmat([leq0],param.p,1);
                    up = repmat([leq0],param.p,1);
                    usol = zeros(param.Nt*param.nu,1);
                    ysol = zeros(param.Nt*param.ny,1);
                    Jsol = zeros(param.Nt,1);
                    gsol = zeros(param.NrCol,param.Nt);
                    uopt = zeros(param.f,1);
                    yopt = zeros(param.f,1);
                    solver = solverSelectDeePC(param);
                    for ti = 1:param.Nt-param.f
                        weights = selectColumns(param,[up;uopt;yp;yopt]);
                        [uopt, yopt, gsol(:,ti)] = SelectDeePC(solver, param.yref(ti+1:ti+param.f), up, yp, weights, param);
                        usol(ti) = uopt(1);
                        xp = simTanks(usol(ti),xp);
                        ysol(ti) = xp(2);
                        up = [up(param.nu+1:end);usol(ti)];
                        yp = [yp(param.ny+1:end);ysol(ti)];
                        Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
                    end
                    CostSelectDeePC = sum(Jsol);
                    fprintf('current cost = %.1f\n', CostSelectDeePC);
                    if CostSelectDeePC < bestCost
                        bestCost = CostSelectDeePC;
                        bestParam.p = p;
                        bestParam.f = f;
                        bestParam.lambdag = lambdag;
                        bestParam.sigma = sigma;
                        bestParam.selectNr = selectNr;
                        fprintf('\nNEW BEST:\n');
                        fprintf('cost = %.4f\n\n', CostSelectDeePC);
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