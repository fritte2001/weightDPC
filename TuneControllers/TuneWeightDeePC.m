clc
clear all
close all
addpath('C:\Casadi')
import casadi.*
addpath(genpath(fullfile('..', 'bin')));
addpath(genpath(fullfile('..', 'binControl')));

blueRGB = [100 143 255]/255;
redRGB = [220 38 127]/255;
yellowRGB = [255 176 0]/255;
orangeRGB = [254 97 0]/255;

% Weight DeePC parameter
WeightDeePCparam.p            = 5;
WeightDeePCparam.f            = 16;
WeightDeePCparam.lambdasigma  = 1e7;
WeightDeePCparam.LambdaWeight  = 2e4;
WeightDeePCparam.gWeight  = 1e-1;
param = setParam(WeightDeePCparam);

pvec = 4:6;
fvec = 15:18;
lambdasigmavec = [1e5 1e6 1e7];
LambdaWeightvec = [1e4 2e4 3e4];
gWeightvec = [1e-2 1e-1 1e0];


%% Store results
results = [];
bestCost = inf;
count = 0
for p = pvec
    for f = fvec
        for lambdasigma = lambdasigmavec
            for LambdaWeight = LambdaWeightvec
                for gWeight = gWeightvec
                    count = count + 1
                    WeightDeePCparam.p            = p;
                    WeightDeePCparam.f            = f;
                    WeightDeePCparam.lambdasigma  = lambdasigma;
                    WeightDeePCparam.LambdaWeight  = LambdaWeight;
                    WeightDeePCparam.gWeight  = gWeight;
                    param = setParam(WeightDeePCparam);
                    
                    fprintf('p = %d\n', p);
                    fprintf('f = %d\n', f);
                    fprintf('lambdasigma = %.1f\n', lambdasigma);
                    fprintf('lambdaW = %.1f\n', LambdaWeight);
                    fprintf('lambda g = %.4f\n', gWeight);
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
                    solver = solverWeightDeePC(param);
                    for ti = 1:param.Nt-param.f
                        weights = calcWeights(up,yp,param);
                        [uopt, yopt, gsol(:,ti)] = WeightDeePC(solver, param.yref(ti+1:ti+param.f), up, yp, weights, param);
                        usol(ti) = uopt(1);
                        xp = simTanks(usol(ti),xp);
                        ysol(ti) = xp(2);        
                        up = [up(param.nu+1:end);usol(ti)];
                        yp = [yp(param.ny+1:end);ysol(ti)];
                        Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
                    end
                    CostWeightDeePC = sum(Jsol);
                    fprintf('current cost = %.1f\n', CostWeightDeePC);
                    if CostWeightDeePC < bestCost
                        bestCost = CostWeightDeePC;
                        bestParam.p = p;
                        bestParam.f = f;
                        bestParam.lambdasigma = lambdasigma;
                        bestParam.LambdaWeight = LambdaWeight;
                        bestParam.gWeight = gWeight;
                        fprintf('\nNEW BEST:\n');
                        fprintf('cost = %.4f\n\n', CostWeightDeePC);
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