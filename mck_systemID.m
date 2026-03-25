%% w08 Extended Kalman Filter Example
%% System IDentification for mck system
clear all; close all; clc
d2r = 180/pi; r2d = 1/d2r;
%% spring mass damper system
m = 1; c = 2; k = 5;
%% State space

A = [
    0 1
    -k/m -c/m
    ];
B = [
    0
    1/m
    ];
C = [1 0];
D = 0;
%% Observerability
% rank(obsv(A,C));
%% discrete domain state-space
T = 0.01;
sysc = ss(A,B,C,D); 
sys = c2d(sysc,T);
F_true = sys.a;
G_true = sys.b;
H_true = sys.c;
H = [1 0 0 0];
%% Initial Conditions for system identification
t = 0:T:15;
% x = [pos vel c k];
nx = 4;
x = zeros(nx,length(t));
% Case1: doublelet input
u = zeros(1,length(t));
start = 0.7; duration = 0.3; mag = 3;
is = floor(start/T)+1; id = floor(duration/T);
% u(is:is+id) = mag;
% u(is+id:is+2*id) = -mag;
% Case2: 3211 input  % u를 sinewave로 지속적으로 흔들어주면 더 잘 따라갈 것 이다.
u(is:is+3*id) = mag;
u(is+3*id:is+5*id) = -mag;
u(is+5*id:is+6*id) = mag;
u(is+6*id:is+7*id) = -mag;
% % Case3: sine wave input
% u = sin(pi*t);

x(:,1) = [0.1 0 c k]';    % true initial state
xp(:,1)=[-0.4 0.2 1 1]';  % guess of initial posteriori estimation
% y(:,1) = H*xp(:,1);     % initialize the measurement (not used)
Pp = 1e2*eye(nx);         % guess of initial error covariance
sigma_Pp(:,1)=sqrt(diag(Pp));
%% Noise
sigma_w = 1e-3*[1 1 1 1]'; % system noise (std of acceleration)
sigma_v = 1e-2;            % measurement noise (std of position sensor)
Q = diag(sigma_w.^2);      % system noise covariance matrix
R = sigma_v^2;             % measurement noise covariance matrix
%% Kalman Fliter Routine

for i = 1:length(t)-1
    %% True dynamics
    x(1:2,i+1) = F_true*x(1:2,i) + G_true*u(i); % system dynamics
    x(3:4,i+1) = x(3:4,i);
    %% ===========================================================
    %% Time update
    %% ===========================================================
    %% Equation 1: Prediction
    x_ = fn_fx(xp(:,i),T,u(i));
    %% Equation 2: Prediction of covariance
    F = fn_JF(x_,T);
    P_ = F*Pp*F' + Q;
    %% ===========================================================
    %% Measurement update
    %% ===========================================================
    %% measurement generation
    y(:,i+1) = H*x(:,i+1) + randn*sigma_v;
    %% Equation 3: Innovation Covariance
    S = H*P_*H' + R;
    %% Equation 4: Residual
    nu = y(:,i+1) - H*x_;
    %% Equation 5: Kalman gain
    K = P_*H'*S^-1;
    %% Equation 6: State update
    xp(:,i+1) = x_ + K*nu;
    %% Equation 7: Covariance update
    Pp=(eye(size(K*H)) - K*H)*P_;
    %% ===========================================================
    %% storing error covariance for ploting
    sigma_Pp(:,i+1) = sqrt(diag(Pp));
    %% storing Kalman gain for ploting
    K_store(i) = norm(K);
end
%% Plot: position estimate x_1
figure(1); clf; hold on;
plot(t,x(1,:),'-b');
plot(t(1:end),y(1:end),'.m');
plot(t,xp(1,:),'-r');
plot(t,u,'k');
xlabel('time, s'); ylabel('x1: m')
legend('real','observation','KF','control')
%% Plot: velocity estimate x_2
figure(2); clf; hold on;
plot(t,x(2,:),'-b');
plot(t,xp(2,:),'-r');
xlabel('time, s'); ylabel('x2: m/s')
legend('true','KF')
%% Plot: c (x_3)
figure(3); clf; hold on;
plot(t,x(3,:),'-b');
plot(t,xp(3,:),'-r');
xlabel('time, s'); ylabel('c, damping coefficient')
legend('true','KF')
%% Plot: k (x_4)
figure(4); clf; hold on;
plot(t,x(4,:),'-b');
plot(t,xp(4,:),'-r');
xlabel('time, s'); ylabel('k, spring coefficient')
legend('true','KF')

%% Plot: Kalman gain norm
figure(5)
plot(t(1:end-1),K_store); grid on
xlabel('time, s'); ylabel('Kalman gain norm')