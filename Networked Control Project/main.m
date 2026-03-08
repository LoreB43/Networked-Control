clear
clc
run('MAT05MultiareaPowerSystem.m')

h=1; %Time sampling
N=5; % n° subsystems


%% State Decomposition


%% Open Loop Analysis

sys=ss(A,B,C,[]);
sysDT=c2d(sys,h);

rho=max(real(eig(A)));

%% Centralized Control

% Continuous Time
ContStruc=ones(size(A));
[Difm]=fixed_modes(A,B,C,N,ContStruc,rounding_n)

% Discrete Time

[Difm]=fixed_modes(F,G,H,N,ContStruc,rounding_n)




