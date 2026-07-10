clc
clear all
close all
addpath('C:\Casadi')
import casadi.*
addpath(genpath(fullfile('..', 'bin')));
addpath(genpath(fullfile('..', 'binControl')));

%% weight-DPC parameters
%% hyper parameters:
% past horizon: param.p
% future horizon: param.f
% weight for g regularization: param.lambdag
% weight for slack regularization: param.sigma
% weight for Lamba matrix: param.LambdaWeight
pvec = [3 4 5 6 7];
fvec = [14 15 16 17 18 19];
lambdasigmavec = [1e2 1e3 1e4 1e5 1e6 1e7];
LambdaWeightvec = [800 900 1000 1100 1200 1300];
gWeightvec = [0.8 0.9 1.0 1.1 1.2 1.3];
iter = size(pvec,2)*size(fvec,2)*size(gWeightvec,2)*size(lambdasigmavec,2)*size(LambdaWeightvec,2);
%% Store results
results = [];
bestCost = 150;
count = 0;
for p = pvec
    for f = fvec
        for lambdasigma = lambdasigmavec
            for LambdaWeight = LambdaWeightvec
                for gWeight = gWeightvec
                    count = count + 1;
                    disp(['Weight-DPC: ', + num2str(count), '/',+ num2str(iter)])
                    WeightDPCparam.p            = p;
                    WeightDPCparam.f            = f;
                    WeightDPCparam.lambdasigma  = lambdasigma;
                    WeightDPCparam.LambdaWeight  = LambdaWeight;
                    WeightDPCparam.gWeight  = gWeight;
                    param = setParam(WeightDPCparam);
                    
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
                    yp = repmat(leq0,param.p,1);
                    up = repmat(leq0,param.p,1);
                    usol = zeros(param.Nt*param.nu,1);
                    ysol = zeros(param.Nt*param.ny,1);
                    Jsol = zeros(param.Nt,1);
                    gsol = zeros(param.NrCol,param.Nt);
                    solver = solverWeightDPC(param);
                    for ti = 1:param.Nt-param.f
                        weights = calcWeights(up,yp,param);
                        [uopt, yopt, gsol(:,ti)] = WeightDPC(solver, param.yref(ti+1:ti+param.f), up, yp, weights, param);
                        usol(ti) = uopt(1);
                        xp = simTanks(usol(ti),xp);
                        ysol(ti) = xp(2);        
                        up = [up(param.nu+1:end);usol(ti)];
                        yp = [yp(param.ny+1:end);ysol(ti)];
                        Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
                        if sum(Jsol)>bestCost
                            break
                        end
                    end
                    CostWeightDPC = sum(Jsol);
                    fprintf('current cost = %.1f\n', CostWeightDPC);
                    if CostWeightDPC < bestCost
                        bestCost = CostWeightDPC;
                        bestParam.p = p;
                        bestParam.f = f;
                        bestParam.lambdasigma = lambdasigma;
                        bestParam.LambdaWeight = LambdaWeight;
                        bestParam.gWeight = gWeight;
                        fprintf('\nNEW BEST:\n');
                        fprintf('cost = %.4f\n\n', CostWeightDPC);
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
%{
Best Hyperparameters:
               p: 5
               f: 15
     lambdasigma: 1000
    LambdaWeight: 1000
         gWeight: 1

Best Cost = 283.74
pvec = [3 4 5];
fvec = [15 16 17 18];
lambdasigmavec = [1e3 1e4 1e5];
LambdaWeightvec = [1e3 5e3 1e4 5e4 1e5 5e5];
gWeightvec = [1e-3 1e-2 1e-1 1e0 1e1 1e2];
%}
%{
Best Hyperparameters:
               p: 5
               f: 15
     lambdasigma: 1000
    LambdaWeight: 1000
         gWeight: 1

Best Cost = 94.3125
%}