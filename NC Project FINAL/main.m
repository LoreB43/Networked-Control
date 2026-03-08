clear all
close all
clc


%% Power Network system
%% Marcello Farina, 19/12/2018
%% Data

addpath('functions')
run('MAT05MultiareaPowerSystem.m')

x0 = zeros(sum(system_data.p),1);
% k=1;
% for j=1:1:system_data.N
%     x0(k:(k+system_data.p(j)-1),1) = diag(rand(system_data.p(j), 1))*[0.1, 0.1, 0.1, 0.1]';
%     k=k+system_data.p(j);
%     %random initialization of the state to plot simulations
% end

k=1;
for j=1:1:system_data.N
    x0(k:(k+system_data.p(j)-1),1) = [0.1, 0.1, 0.05, 0.05]';
    k=k+system_data.p(j);
end

% x0= [[0.1, 0.1, 0.05, 0.05], [0, 0, 0, 0],[0, 0, 0, 0],[0, 0, 0, 0],[0, 0, 0, 0]]';


conclusion = '';
conclusion_dt = '';


%% Continuous time: open-loop stability
disp('Studying the CONTINUOUS time OPEN LOOP system...');

control = decisionset;
control.theta = pi/6;
control.alpha= 0.2;

results_OL.poles = eig(A);

% Create continuous-time state-space model
sys_ct = ss(A, B, C, D);
figure()
sigma(sys_ct)  % compute the singular values
grid on
S=svd(A);

% Check if open-loop system is asymptotically stable
Continuous_eigenvalues = round(eig(A),4);       % rounded for numerical reasons
spectral_abscissa = max(real(Continuous_eigenvalues));

if spectral_abscissa < 0
    disp(['The continuous-time system is open-loop asymptotically stable.', newline]);
elseif spectral_abscissa==0
    disp(['The continuous-time system is open-loop SIMPLE stable', newline])
else
    disp(['The continuous-time system is NOT open-loop asymptotically stable.', newline]);
end

% free evolution of the open loop system
sim_free(A, 20 , x0, 'continuous', 'Continuous time: Open-Loop Stability')

ct_constraints(control, results_OL);
%% CENTRALIZED STRUCTURE
%% STANDARD CONTROLLER (centralized)


control.control_strategy = 'Standard';
control.fixedmodes= 'off';
control.ContStruc='Centralized';

control.plot= 'on';
control.reduced_effort=0;

control.TOL = 1e-3;



control_c1= control;
results_c1 = Continuous_control(system_data, x0, control);

ct_constraints(control_c1, results_c1);
% control.reduced_effort=1;
% results_cstand = Continuous_control(system_data, x0, control);


%% H2 NORM CONTROLLER (centralized)
control.control_strategy = 'H2 norm';
control.ContStruc='Centralized';
control.Q = blkdiag(diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]));
control.R = diag([10 10 10 10 5]);

results_cnorm = Continuous_control(system_data, x0, control);

%% DECENTRALIZED STRUCTURE
%% STANDARD CONTROL (decentralized)
% control_decisions = decisionset;
control.ContStruc = 'Decentralized';
control.control_strategy= 'Standard';
control.fixedmodes= 'off';
control.reduced_effort=0;


results_d1 = Continuous_control(system_data, x0, control);
% control.reduced_effort=1;
% results_dstand = Continuous_control(system_data, x0, control);

%% H2 NORM CONTROL (decentralized)
control.control_strategy = 'H2 norm';
control.ContStruc='Decentralized';
control.Q = blkdiag(diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]));
control.R = diag([10 10 10 10 5]);

results_dnorm = Continuous_control(system_data, x0, control);
%% DISTRIBUTED STRUCTURE

% Choise of the type of Distributed control structure
control.ContStruc='Bidir string';
control.control_strategy = 'Standard';
control.fixedmodes= 'off';
control.reduced_effort=0;
results_string=Continuous_control(system_data, x0, control);

control.ContStruc='Bidir star';
results_star=Continuous_control(system_data, x0, control);


%% Discrete time
disp('Studying the DISCRETE time OPEN LOOP system...');
% Create discrete time system
h = 1; % Sampling time in seconds
sys_ct = ss(A, B, C, D);
sys_dt = c2d(sys_ct, h);
F = sys_dt.A;
G = sys_dt.B;
H = sys_dt.C;
D = sys_dt.D;
step=h;

control = decisionset;
control.gamma = -0.2;
control.delta = 0.6;

results_OL_dt.poles=eig(F);

% Check if open-loop system is asymptotically stable
Discrete_eigenvalues = round(eig(F),4);
spectral_radius = max(abs(Discrete_eigenvalues));

if spectral_radius < 1
    disp(['The discrete-time system is open-loop asymptotically stable.', newline]);
elseif spectral_radius==1
    disp(['The discrete-time system is open-loop SIMPLE stable.', newline])
else
    disp(['The discrete-time system is NOT open-loop asymptotically stable.', newline]);
end

% free evolution of the open loop system
sim_free(F, 20 , x0, 'discrete', 'Discrete time: Open-Loop Stability')

dt_constraint(control, results_OL_dt);

%% CENTRALIZED CONTROL

control.control_strategy = 'Standard';
control.fixedmodes= 'off';
control.ContStruc='Centralized';



control.plot= 'on';
control.reduced_effort = 0;
control.TOL = 1e-2;
control.a_l =1e-7;
control.a_y=1e-7;


DTresults_c1 = Discrete_control(system_data, x0, control);

dt_constraint(control, DTresults_c1);

%% H2 NORM CENTRALIZED

control.control_strategy = 'H2 norm';
control.Q = blkdiag(diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]), diag([500 0.01 0.01 10]));
control.R = diag([10 10 10 10 5]);

DTresults_cnorm = Discrete_control(system_data, x0, control);


%% DECENTRALIZED
control.control_strategy = 'Standard';

DTresults_d1 = Discrete_control(system_data, x0, control);
%% H2 NORM DECENTRALIZED
control.control_strategy = 'H2 norm';
control.ContStruc='Decentralized';
DTresults_dnorm = Discrete_control(system_data, x0, control);
%% BIDIR STRING
control.control_strategy = 'Standard';
control.ContStruc='Bidir string';
DTresults_string = Discrete_control(system_data, x0, control);
%% BIDIR STAR
control.control_strategy = 'Standard';
control.ContStruc='Bidir star';
DTresults_star = Discrete_control(system_data, x0, control);


%% plot recap
clc
disp(['RECAP: ', conclusion])
disp(['RECAP: ', conclusion_dt])