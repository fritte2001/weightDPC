clc
clear all
close all
addpath("..")
rng(8); 
Ts = 1;
NN = 1000;   % number of time steps 
time = 1:1:NN;
time = time.*Ts;

x     = zeros(2,NN+1);
u = ones(NN,1);


%{
u(1:250) = 2;
u(251:500) = 7;
u(501:750) = 13;
u(751:1000) = 18;
%% Generate PRBS signal
prbs = idinput(NN,'prbs');
A = 0.5;
prbs = A * prbs;
u = u + prbs;
%}

% First 500 samples: ramp up from 1 to 21
u(1:200) = 5;
u(201:400) = linspace(5,10,200);
u(401:600) = 10;
u(601:800) = linspace(10,15,200);
u(801:1000) = 15;

%% Generate PRBS signal
prbs = idinput(NN,'prbs');
A = 1;
prbs = A * prbs;
u = u + prbs;

%{
% 1. Constant low value
u(1:100) = 2;

% 2. Ramp up
u(101:250) = linspace(2,22,150);

% 3. Constant high value
u(251:350) = 22;

% 4. Ramp down
u(351:500) = linspace(22,0,150);

% 5. Oscillatory excitation around middle
k = 501:750;
u(k) = 11 + 8*sin(2*pi*5*(k-501)/250) ...
          + 2*sin(2*pi*17*(k-501)/250);

% 6. Smooth nonlinear sweep covering full domain
k = 751:1000;
u(k) = 11 + 11*sin(2*pi*(k-751)/250).^3;

%% Limit values strictly to [0,22]
u = max(min(u,22),0);
%}


for i = 1:NN
    x(:,i+1) = simTanks(u(i),x(:,i));
end

udata = u;
ydata = x(2,1:end-1)';
y1data = x(1,1:end-1)';
save('Y1Data.mat', 'y1data');
save('IOData.mat', 'udata', 'ydata');

figure()
grid on
plot(time,ydata,'LineWidth',1.5); hold on;
plot(time,udata,'LineWidth',1.5); hold on;
legend('Output','Input')
xlabel('Time (-)')
grid on

