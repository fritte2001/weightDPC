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

% DeePC parameter
DeePCparam.p            = 4;
DeePCparam.f            = 17;
DeePCparam.lambdag      = 500;
DeePCparam.lambdasigma  = 1e7;
param = setParam(DeePCparam);

%-------------------------------------------------------------------------
%% Run DeePC
%% hyper parameters:
% past horizon: param.p
% future horizon: param.f
% weight for g regularization: param.lambdag
% weight for slack regularization: param.sigma

pvec = 4:15;
fvec = 5:20;
lambdagvec = [500 1000 1500 2000];
lambdasigmavec = [1e4 1e5 1e6 1e7];
%% Store results
results = [];
bestCost = inf;
count = 0
for p = pvec
    for f = fvec
        for lambdag = lambdagvec
            for sigma = lambdasigmavec
                count = count + 1
                DeePCparam.p            = p;
                DeePCparam.f            = f;
                DeePCparam.lambdag      = lambdag;
                DeePCparam.lambdasigma  = sigma;
                param = setParam(DeePCparam);
                %{
                %-------------------------------------------------------------------------
                %% Initialize plot
                figure(1)
                subplot(3,1,1)
                hold on
                grid on
                xlabel('');
                ylabel('output in cm');
                title('Water tanks');
                xlim([0 (param.Nt-param.f)*param.h])
                legendEntries = {};
                plot(param.t, param.yref, 'Color', [0.5 0.5 0.5], 'LineWidth', 2)
                legendEntries{end+1} = sprintf('Reference output');
                
                subplot(3,1,2)
                hold on
                grid on
                title('')
                ylabel('input in V');
                xlim([0 (param.Nt-param.f)*param.h])
                xlabel('time (-)');
                
                subplot(3,1,3)
                hold on
                grid on
                title('')
                ylabel('Stage cost');
                xlim([0 (param.Nt-param.f)*param.h])
                xlabel('time (-)')
                %}
                fprintf('p = %d\n', p);
                fprintf('f = %d\n', f);
                fprintf('lambda_g = %.1f\n', lambdag);
                fprintf('sigma = %.1f\n', sigma);
                %% Initialize system
                %-------------------------------------------------------------------------
                leq0 = 1e-6;
                xinit = [leq0;leq0];
                uinit = repmat([leq0],param.p,1);
                yinit = repmat([leq0],param.p,1);
                yp = yinit;
                up = uinit;
                xp = xinit;
                usol = zeros(param.Nt*param.nu,1);
                ysol = zeros(param.Nt*param.ny,1);
                Jsol = zeros(param.Nt,1);
                %subplot(3,1,1);
                %yplot = plot(0,yinit(end),'Color',redRGB, 'LineWidth',0.5);
                %legendEntries{end+1} = sprintf('DeePC');
                %legend(legendEntries, 'Location', 'best');
                
                %subplot(3,1,2);
                %uplot = plot(0,uinit(end),'Color',redRGB, 'LineWidth',1);
                
                %subplot(3,1,3);
                %Jplot = plot(0,0,'Color',redRGB, 'LineWidth',1);
                
                solver = solverDeePC(param);
                for ti = 1:param.Nt-param.f
                    [uopt, yopt, gopt] = DeePC(solver,up,yp,param.yref(ti+1:ti+param.f),param);
                    usol(ti) = uopt(1);
                    xp = simTanks(usol(ti),xp);
                    ysol(ti) = xp(2);
                    
                    up = [up(param.nu+1:end);usol(ti)];
                    yp = [yp(param.ny+1:end);ysol(ti)];
                    Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
                    %disp(['DeePC: ', + num2str(ti), '/',+ num2str(param.Nt-param.f)])
                    %set(yplot, 'XData', param.t(1:ti), 'YData', ysol(1:ti));
                    %set(uplot, 'XData', param.t(1:ti), 'YData', usol(1:ti));
                    %set(Jplot, 'XData', param.t(1:ti), 'YData', Jsol(1:ti));
                end
                CostDeePC = sum(Jsol);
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