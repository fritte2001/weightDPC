clc
clear all
close all
addpath('C:\Casadi')
import casadi.*
addpath(genpath(fullfile('', 'bin')));
addpath(genpath(fullfile('', 'binControl')));

blueRGB = [100 143 255]/255;
redRGB = [220 38 127]/255;
yellowRGB = [255 176 0]/255;
orangeRGB = [254 97 0]/255;

Simulate = [1 1 1 0]; %[DeePC, SelectDPC, WeightDPC, WeightSPC]

% DeePC parameter
DeePCparam.p            = 4;
DeePCparam.f            = 16;
DeePCparam.lambdag      = 300;
DeePCparam.lambdasigma  = 1e7;

SelectDPCparam.p            = 4;
SelectDPCparam.f            = 16;
SelectDPCparam.lambdag      = 200;
SelectDPCparam.lambdasigma  = 1e7;
SelectDPCparam.selectNr     = 500;

WeightDPCparam.p            = 5;
WeightDPCparam.f            = 15;
WeightDPCparam.lambdasigma  = 1e5;
WeightDPCparam.LambdaWeight  = 1e4;
WeightDPCparam.gWeight  = 1e-2;

param = setParam(DeePCparam);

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

subplot(3,1,3)
hold on
grid on
title('')
ylabel('Stage cost');
xlim([0 (param.Nt-param.f)*param.h])
xlabel('time (-)')

%-------------------------------------------------------------------------
%% Run DeePC
%% hyper parameters:
% past horizon: param.p
% future horizon: param.f
% weight for g regularization: param.lambdag
% weight for slack regularization: param.sigma
if Simulate(1)
    param = setParam(DeePCparam);
    leq0 = 1e-6;
    xp = [leq0;leq0];
    yp = repmat([leq0],param.p,1);
    up = repmat([leq0],param.p,1);
    xsolDeePC = zeros(2,param.Nt);
    usol = zeros(param.Nt*param.nu,1);
    ysol = zeros(param.Nt*param.ny,1);
    Jsol = zeros(param.Nt,1);
    gsol = zeros(param.NrCol,param.Nt);
    subplot(3,1,1);
    yplot = plot(0,yp(end),'Color',redRGB, 'LineWidth',2);
    legendEntries{end+1} = sprintf('DeePC');
    legend(legendEntries, 'Location', 'best');

    subplot(3,1,2);
    uplot = plot(0,up(end),'Color',redRGB, 'LineWidth',1);
    
    subplot(3,1,3);
    Jplot = plot(0,0,'Color',redRGB, 'LineWidth',1);

    solver = solverDeePC(param);
    for ti = 1:param.Nt-param.f
        [uopt, yopt, gsol(:,ti)] = DeePC(solver,up,yp,param.yref(ti+1:ti+param.f),param);
        usol(ti) = uopt(1);
        xsolDeePC(:,ti) = xp;
        xp = simTanks(usol(ti),xp);
        ysol(ti) = xp(2);
        up = [up(param.nu+1:end);usol(ti)];
        yp = [yp(param.ny+1:end);ysol(ti)];
        Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
        disp(['DeePC: ', + num2str(ti), '/',+ num2str(param.Nt-param.f)])
        set(yplot, 'XData', param.t(1:ti), 'YData', ysol(1:ti));
        set(uplot, 'XData', param.t(1:ti), 'YData', usol(1:ti));
        set(Jplot, 'XData', param.t(1:ti), 'YData', Jsol(1:ti));
    end
    CostDeePC = sum(Jsol);
    gDeePC = abs(sum(gsol,2));
    gsolDeePC = gsol;
    ysolDeePC = ysol;
    JsolDeePC = Jsol;
end

%-------------------------------------------------------------------------
%% Run Select-DPC
% Norm-based Data Selection
%% hyper parameters:
% past horizon: param.p
% future horizon: param.f
% weight for g regularization: param.lambdag
% weight for slack regularization: param.sigma
% number of columns: NrCol
if Simulate(2)
    param = setParam(SelectDPCparam);
    leq0 = 1e-6;
    xp = [leq0;leq0];
    yp = repmat([leq0],param.p,1);
    up = repmat([leq0],param.p,1);
    xsolSelectDPC = zeros(2,param.Nt);
    usol = zeros(param.Nt*param.nu,1);
    ysol = zeros(param.Nt*param.ny,1);
    Jsol = zeros(param.Nt,1);
    gsol = zeros(param.NrCol,param.Nt);
    subplot(3,1,1);
    yplot = plot(0,yp(end),'Color',blueRGB, 'LineWidth', 2);
    legendEntries{end+1} = sprintf('select-DPC');
    legend(legendEntries, 'Location', 'best');

    subplot(3,1,2);
    uplot = plot(0,up(end),'Color',blueRGB, 'LineWidth',1);
    
    subplot(3,1,3);
    Jplot = plot(0,0,'Color',blueRGB, 'LineWidth',1);
    
    solver = solverSelectDPC(param);
    uopt = zeros(param.f,1);
    yopt = zeros(param.f,1);
    for ti = 1:param.Nt-param.f
        weights = selectColumns(param,[up;uopt;yp;yopt]);
        [uopt, yopt, gsol(:,ti)] = SelectDPC(solver, param.yref(ti+1:ti+param.f), up, yp, weights, param);
        usol(ti) = uopt(1);
        xsolSelectDPC(:,ti) = xp;
        xp = simTanks(usol(ti),xp);
        ysol(ti) = xp(2);
        
        up = [up(param.nu+1:end);usol(ti)];
        yp = [yp(param.ny+1:end);ysol(ti)];
        Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
        disp(['select-DPC: ', + num2str(ti), '/',+ num2str(param.Nt-param.f)])
        set(yplot, 'XData', param.t(1:ti), 'YData', ysol(1:ti));
        set(uplot, 'XData', param.t(1:ti), 'YData', usol(1:ti));
        set(Jplot, 'XData', param.t(1:ti), 'YData', Jsol(1:ti));
    end
    CostSelectDPC = sum(Jsol);
    gSelectDPC = abs(sum(gsol,2));
    gsolSelectDPC = gsol;
    ysolSelectDPC = ysol;
    JsolSelectDPC = Jsol;
end

%-------------------------------------------------------------------------
%% Run DPC with data preferences
%% hyper parameters:
% past horizon: param.p
% future horizon: param.f
% weight for g regularization: param.lambdag
% offset for g regularizatoin for all columns: ...
% weight for slack regularization: param.sigma
if Simulate(3)
    param = setParam(WeightDPCparam);
    leq0 = 1e-6;
    xp = [leq0;leq0];
    yp = repmat([leq0],param.p,1);
    up = repmat([leq0],param.p,1);
    xsolWeightDPC = zeros(2,param.Nt);
    usol = zeros(param.Nt*param.nu,1);
    ysol = zeros(param.Nt*param.ny,1);
    Jsol = zeros(param.Nt,1);
    gsol = zeros(param.NrCol,param.Nt);
    subplot(3,1,1);
    yplot = plot(0,yp(end),'Color',yellowRGB, 'LineWidth',2);
    legendEntries{end+1} = sprintf('weight-DPC');
    legend(legendEntries, 'Location', 'best');

    subplot(3,1,2);
    uplot = plot(0,up(end),'Color',yellowRGB, 'LineWidth',1);
    
    subplot(3,1,3);
    Jplot = plot(0,0,'Color',yellowRGB, 'LineWidth',1);
    
    solver = solverWeightDPC(param);
    for ti = 1:param.Nt-param.f
        weights = calcWeights(up,yp,param);
        [uopt, yopt, gsol(:,ti)] = WeightDPC(solver, param.yref(ti+1:ti+param.f), up, yp, weights, param);
        usol(ti) = uopt(1);
        xsolWeightDPC(:,ti) = xp;
        xp = simTanks(usol(ti),xp);
        ysol(ti) = xp(2);
        
        up = [up(param.nu+1:end);usol(ti)];
        yp = [yp(param.ny+1:end);ysol(ti)];
        Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
        disp(['weight-DPC: ', + num2str(ti), '/',+ num2str(param.Nt-param.f)])
        set(yplot, 'XData', param.t(1:ti), 'YData', ysol(1:ti));
        set(uplot, 'XData', param.t(1:ti), 'YData', usol(1:ti));
        set(Jplot, 'XData', param.t(1:ti), 'YData', Jsol(1:ti));
    end
    CostWeightDPC = sum(Jsol);
    gWeightDPC = abs(sum(gsol,2));
    gsolWeightDPC = gsol;
    ysolWeightDPC = ysol;
    JsolWeightDPC = Jsol;
end

%-------------------------------------------------------------------------
%% Run SPC with data preferences
%% hyper parameters:
% past horizon: param.p
% future horizon: param.f
% weight for g regularization: param.lambdag
% offset for g regularizatoin for all columns: ...
% weight for slack regularization: param.sigma
if Simulate(4)
    param = setParam(WeightDPCparam);
    leq0 = 1e-6;
    xp = [leq0;leq0];
    yp = repmat([leq0],param.p,1);
    up = repmat([leq0],param.p,1);
    usol = zeros(param.Nt*param.nu,1);
    ysol = zeros(param.Nt*param.ny,1);
    Jsol = zeros(param.Nt,1);
    gsol = zeros(param.NrCol,param.Nt);
    subplot(3,1,1);
    yplot = plot(0,yp(end),'Color',orangeRGB, 'LineWidth',2);
    legendEntries{end+1} = sprintf('Weight-SPC');
    legend(legendEntries, 'Location', 'best');

    subplot(3,1,2);
    uplot = plot(0,up(end),'Color',orangeRGB, 'LineWidth',1);
    
    subplot(3,1,3);
    Jplot = plot(0,0,'Color',orangeRGB, 'LineWidth',1);
    
    solver = solverWeightSPC(param);
    for ti = 1:param.Nt-param.f
        weights = calcWeights(up,yp,param);
        [uopt, yopt] = WeightSPC(solver, param.yref(ti+1:ti+param.f), up, yp, weights, param);
        usol(ti) = uopt(1);
        xp = simTanks(usol(ti),xp);
        ysol(ti) = xp(2);
        
        up = [up(param.nu+1:end);usol(ti)];
        yp = [yp(param.ny+1:end);ysol(ti)];
        Jsol(ti) = (param.yref(ti+1)-ysol(ti))^2*param.Q(1,1) + usol(ti)^2*param.R(1,1);
        disp(['Weight-SPC: ', + num2str(ti), '/',+ num2str(param.Nt-param.f)])
        set(yplot, 'XData', param.t(1:ti), 'YData', ysol(1:ti));
        set(uplot, 'XData', param.t(1:ti), 'YData', usol(1:ti));
        set(Jplot, 'XData', param.t(1:ti), 'YData', Jsol(1:ti));
    end
    CostWeightSPC = sum(Jsol);
end

figure(1)
exportgraphics(gcf,"WaterTanksDPC.pdf", ContentType="vector")

figure(2)
hold on
grid on
legendEntries = {};
if Simulate(1)
    plot(gDeePC/norm(gDeePC), 'Color', redRGB, 'LineWidth',1)
    legendEntries{end+1} = sprintf('DeePC');
    legend(legendEntries, 'Location', 'best');
end
if Simulate(2)
    plot(gSelectDPC/norm(gSelectDPC), 'Color', blueRGB, 'LineWidth',1)
    legendEntries{end+1} = sprintf('select-DPC');
    legend(legendEntries, 'Location', 'best');
end
if Simulate(3)
    plot(gWeightDPC/norm(gWeightDPC), 'Color', yellowRGB, 'LineWidth',1)
    legendEntries{end+1} = sprintf('weight-DPC');
    legend(legendEntries, 'Location', 'best');
end
xlabel('Column of the data matrix')
ylabel('total use of this column')

figure(3)
plot(param.udata)
xlabel('time in s',Interpreter='latex',FontSize = 16)
ylabel('voltage in V',Interpreter='latex',FontSize = 16)
grid on
ylim([3 17])
fig = gcf;
fig.Position = [100 100 400 300];

figure(11)
plot(param.t(1:101), param.yref(1+1:101+1), 'Color', [0.5 0.5 0.5], 'LineWidth', 2)
hold on
grid on
plot(param.t(1:101),ysolDeePC(1:101), 'Color',redRGB, 'LineWidth',2)
plot(param.t(1:101),ysolSelectDPC(1:101), 'Color',blueRGB, 'LineWidth',2)
plot(param.t(1:101),ysolWeightDPC(1:101), 'Color',yellowRGB, 'LineWidth',1.5)
xlabel('time in s',Interpreter='latex', FontSize=12)
ylabel('$y$ in cm', Interpreter='latex', FontSize=12)
xlim([0 100])
ylim([0 16])
legend('reference output','DeePC', 'select-DPC', 'weight-DPC', 'Location', 'northwest',Interpreter='latex',FontSize = 10)
fig = gcf;
fig.Position = [100 100 500 300];
exportgraphics(gcf,"figures/outputRef.pdf", ContentType="vector")

figure(12)
plot(param.t(1:101),JsolDeePC(1:101), 'Color',redRGB, 'LineWidth',2)
hold on
grid on
plot(param.t(1:101),JsolSelectDPC(1:101), 'Color',blueRGB, 'LineWidth',2)
plot(param.t(1:101),JsolWeightDPC(1:101), 'Color',yellowRGB, 'LineWidth',1.5)
xlabel('time in s',Interpreter='latex', FontSize=10)
ylabel('stage cost', Interpreter='latex', FontSize=10)
xlim([0 100])
legend('DeePC', 'select-DPC', 'weight-DPC', 'Location', 'northeast',Interpreter='latex',FontSize = 10)
fig = gcf;
fig.Position = [100 100 400 200];
exportgraphics(gcf,"figures/stagecost.pdf", ContentType="vector")

figure(15)
ax1=subplot(2,1,1)
plot(param.t(1:101), param.yref(1+1:101+1), 'Color', [0.5 0.5 0.5], 'LineWidth', 2)
hold on
grid on
plot(param.t(1:101),ysolDeePC(1:101), 'Color',redRGB, 'LineWidth',2)
plot(param.t(1:101),ysolSelectDPC(1:101), 'Color',blueRGB, 'LineWidth',2)
plot(param.t(1:101),ysolWeightDPC(1:101), 'Color',yellowRGB, 'LineStyle', '--', 'LineWidth',2)
ylabel('$y$ in cm', Interpreter='latex', FontSize=10)
xlim([0 100])
ylim([0 16])
ax2=subplot(2,1,2)
plot(param.t(1:101),JsolDeePC(1:101), 'Color',redRGB, 'LineWidth',2)
hold on
grid on
plot(param.t(1:101),JsolSelectDPC(1:101), 'Color',blueRGB, 'LineWidth',2)
plot(param.t(1:101),JsolWeightDPC(1:101), 'Color',yellowRGB,'LineStyle', '--' , 'LineWidth',2)
xlabel('time in s',Interpreter='latex', FontSize=10)
ylabel('stage cost', Interpreter='latex', FontSize=10)
xlim([0 100])
legend('DeePC', 'select-DPC', 'weight-DPC', 'Location', 'northeast',Interpreter='latex',FontSize = 10)
% Move subplots closer together
ax1.Position = [0.15 0.55 0.80 0.38];
ax2.Position = [0.15 0.10 0.80 0.38];
fig = gcf;
fig.Position = [100 100 400 300];
exportgraphics(gcf,"figures/stagecost_output.pdf", ContentType="vector")

figure(13)
clims = [0,0.04];
ax1 = subplot(1,3,1);
imagesc(abs(gsolDeePC(:,1:100)),clims);
title('DeePC', Interpreter='latex', FontSize=10);
xlabel('time in s', Interpreter='latex', FontSize=10);
ylabel('$|g_i|$', Interpreter='latex', FontSize=10);
ax2 = subplot(1,3,2);
imagesc(abs(gsolSelectDPC(:,1:100)),clims);
title('select-DPC', Interpreter='latex', FontSize=10);
xlabel('time in s', Interpreter='latex', FontSize=10);
ax3 = subplot(1,3,3);
imagesc(abs(gsolWeightDPC(:,1:100)),clims);
title('weight-DPC', Interpreter='latex', FontSize=10);
xlabel('time in s', Interpreter='latex', FontSize=10);
colormap("sky")
% Make all axes the same size
set([ax1 ax2 ax3], 'PositionConstraint', 'innerposition')
ax1.Position = [0.08 0.15 0.24 0.75];
ax2.Position = [0.37 0.15 0.24 0.75];
ax3.Position = [0.66 0.15 0.24 0.75];
ax2.YTick = [];
ax2.YTickLabel = [];
ax3.YTick = [];
ax3.YTickLabel = [];
% Add one colorbar outside the subplot region
cb = colorbar(ax3);
cb.Position = [0.92 0.15 0.015 0.75];
fig = gcf;
fig.Position = [100 100 400 200];
exportgraphics(gcf,"figures/heatmap.pdf",ContentType="vector")

load("Y1Data.mat")
param = setParam(DeePCparam);
y1Hankel = haenkel(y1data,param.l,1);
y2Hankel = haenkel(param.ydata,param.l,1);
for ti = 1:param.Nt-param.f
    for ci = 1:param.NrCol
        trueDistanceDeePC(ci,ti) = norm([y1Hankel(param.p+1,ci);y2Hankel(param.p+1,ci)]-xsolDeePC(:,ti));
    end
end
param = setParam(SelectDPCparam);
y1Hankel = haenkel(y1data,param.l,1);
y2Hankel = haenkel(param.ydata,param.l,1);
for ti = 1:param.Nt-param.f
    for ci = 1:param.NrCol
        trueDistanceSelectDPC(ci,ti) = norm([y1Hankel(param.p+1,ci);y2Hankel(param.p+1,ci)]-xsolSelectDPC(:,ti));
    end
end
param = setParam(WeightDPCparam);
y1Hankel = haenkel(y1data,param.l,1);
y2Hankel = haenkel(param.ydata,param.l,1);
for ti = 1:param.Nt-param.f
    for ci = 1:param.NrCol
        trueDistanceWeightDPC(ci,ti) = norm([y1Hankel(param.p+1,ci);y2Hankel(param.p+1,ci)]-xsolWeightDPC(:,ti));
    end
end
figure(14)
clims = [0,50];
ax1 = subplot(1,3,1);
imagesc(trueDistanceDeePC(:,1:100),clims);
title('DeePC', Interpreter='latex', FontSize=10);
xlabel('time in s', Interpreter='latex', FontSize=10);
ylabel('column index', Interpreter='latex', FontSize=10);
ax2 = subplot(1,3,2);
imagesc(trueDistanceSelectDPC(:,1:100),clims);
title('select-DPC', Interpreter='latex', FontSize=10);
xlabel('time in s', Interpreter='latex', FontSize=10);
ax3 = subplot(1,3,3);
imagesc(trueDistanceWeightDPC(:,1:100),clims);
title('weight-DPC', Interpreter='latex', FontSize=10);
xlabel('time in s', Interpreter='latex', FontSize=10);
colormap("sky")
% Make all axes the same size
set([ax1 ax2 ax3], 'PositionConstraint', 'innerposition')
ax1.Position = [0.08 0.15 0.24 0.75];
ax2.Position = [0.37 0.15 0.24 0.75];
ax3.Position = [0.66 0.15 0.24 0.75];
ax2.YTick = [];
ax2.YTickLabel = [];
ax3.YTick = [];
ax3.YTickLabel = [];
% Add one colorbar outside the subplot region
cb = colorbar(ax3);
cb.Position = [0.92 0.15 0.015 0.75];
fig = gcf;
fig.Position = [100 100 400 200];
exportgraphics(gcf,"figures/TrueDistance.pdf",ContentType="vector")

figure(16)
subplot(1,2,1)
plot(param.udata,'Color',blueRGB)
grid on
xlabel('time in s',Interpreter='latex',FontSize = 10)
ylabel('voltage in V',Interpreter='latex',FontSize = 10)
ylim([0 20])
subplot(1,2,2)
plot(param.ydata,'Color',blueRGB, LineWidth=1.5)
grid on
xlabel('time in s',Interpreter='latex',FontSize = 10)
ylabel('water level in cm',Interpreter='latex',FontSize = 10)
ylim([0 62])
fig = gcf;
fig.Position = [100 100 400 150];
exportgraphics(gcf,"figures/WaterTanksInputOutput.pdf", ContentType="vector")

figure(1)
exportgraphics(gcf,"figures/WaterTanksDPC.pdf", ContentType="vector")

figure(2)
exportgraphics(gcf,"figures/WaterTanksColumns.pdf", ContentType="vector")

figure(3)
exportgraphics(gcf,"figures/WaterTanksInput.pdf", ContentType="vector")
