function [results] = Discrete_control(system_data, x0, control_decisions)
% Discrete_control - computes the discrete time control system matrix K
%                      taking into account different possible control
%                      structures (centralized/decentralized/distributed)
%                      and strategies (standars or H2 norm)
%
% Inputs:
%
% system_data: a structure which contains the important data and parameter
%              of the system configuration (example,
%              system_data.system_matrix contains the matrixes of the
%              system, but also N the number of subsystems, ecc)
% x0: random initial state to compute and plot the free response of the
%     system
% control: it is a structure which contains all the control
%                    decisions (parameter to tune ecc)
%
% Output:
%
% K: the matrix for the feedback control F_CL=(F+B*K)
% fm: possible fixed modes for the ContStruc used
% norm_K: the norm of the matrix K (indicated the control use)
% settling_time: time to reach the equilibrium
% feas: if it returnes 0 the optimization problem is feasible and it
%       doesn't encounter any problem 
% time_elapsed: it is the time elapsed to solve the optimization problem (
%               introduced for solution comparison)




%% Initialize the Contralized problem

% System matrixes

sys_matrix = system_data.sys_matrix;
A = sys_matrix{1};
B = sys_matrix{2};
C = sys_matrix{3};
D = sys_matrix{4};
sys_ct = ss(A, B, C, D);
sys_dt = c2d(sys_ct, control_decisions.sampling_time);
[F,G,H,D]=ssdata(sys_dt);

N = system_data.N;
m = system_data.m;
p = system_data.p;

% Control Decisions

delta = control_decisions.delta;
gamma = control_decisions.gamma;

a_l = control_decisions.a_l;
a_y = control_decisions.a_y;

Q = control_decisions.Q;
R = control_decisions.R;

TOL = control_decisions.TOL; % tollerance for the description of the constraints
control_strategy = control_decisions.control_strategy; % Standard or H2 Norm
reduced_effort = control_decisions.reduced_effort;

if strcmp(control_decisions.ContStruc, 'Centralized')
    ContStruc = ones(N,N);
elseif strcmp(control_decisions.ContStruc, 'Decentralized')
    ContStruc = diag(ones(N,1));
elseif strcmp(control_decisions.ContStruc, 'Bidir string')
    ContStruc = diag(ones(N, 1)) | diag(ones(N-1, 1), -1) | diag(ones(N-1, 1), 1);
elseif strcmp(control_decisions.ContStruc, 'Bidir star')
    ContStruc = diag(ones(N, 1));
    ContStruc(1, :) = ones(size(ContStruc(1, :)));
    ContStruc(:, 1) = ones(size(ContStruc(:, 1)));
else
    disp('ContStruc errata')
end

[P,L,F,ntot] = LMI_matrices(F,N,ContStruc,m,p); % rewrite the form for the solver
options = sdpsettings('verbose', 0, 'solver','sedumi');
stability = [P-F*P*F'-F*L'*G'-G*L*F' G*L;
            L'*G' P];

%% Compute fixed modes for continuous time

[fm] = fixed_modes(F,G,H,N,ContStruc,3,m,p);


if isempty(fm)
    if strcmp(control_decisions.fixedmodes, 'on')
        disp(['The ' control_decisions.ContStruc ' system has NO fixed modes.' newline]);
    end
else
    disp(['The ' control_decisions.ContStruc ' system HAS fixed modes' newline]);
    disp(['The final fixed modes for ' control_decisions.ContStruc ' control are:' newline]);
    disp(fm);
end





%% Static state-feedback standard controller
tic
if strcmp(control_strategy, 'Standard')
    
    if reduced_effort==0
        % Enforcing the poles to be lower than delta
        LMIconstr=[[(delta^2-gamma^2)*P-F*P*F'-F*L'*G'-G*L*F'-gamma*(P*F'+L'*G'+G*L+F*P) G*L;
            L'*G' P]>=TOL*eye(ntot*2)];
        % radius_const=[(delta^2)*P-F*P*F'-F*L'*G'-G*L*F', G*L; L'*G', P];
        % LMIconstr = [stability>=TOL*eye(2*ntot)]+[radius_const>=TOL*eye(length(radius_const))];
        J = optimize(LMIconstr,[],options);
    elseif reduced_effort==1
        % reduce the effort of the control gain
        ky = sdpvar(1);
        kl = sdpvar(1);
        kl_const = [kl*eye(ntot), L';
            L, eye(N)];
        ky_const = [ky*eye(ntot), eye(ntot); 
            eye(ntot), P];
        radius_const=[[(delta^2+gamma^2)*P-F*P*F'-F*L'*G'-G*L*F'-gamma*(P*F'+L'*G'+G*L+F*P) G*L;
            L'*G' P]>=TOL*eye(ntot*2)];
        % Compute the cost function
        LMIconstr = [radius_const>=TOL*eye(length(radius_const))]+...
            [kl_const>=TOL*eye(ntot+N)]+[ky_const>=TOL*eye(2*ntot)];
        J = optimize(LMIconstr,[a_l*kl+a_y*ky],options);
    end
elseif strcmp(control_strategy, 'H2 norm')
    % Obtain the matrices for LMI
    % Introduce the constraints for the cost function
    C_h2=[sqrtm(Q); zeros(N,ntot)];
    D_h2=[zeros(ntot,N); sqrtm(R)];
    
    S=sdpvar(ntot+N);
    
    H2=[S C_h2*P+D_h2*L;
        L'*D_h2'+P*C_h2' P];
    LMIconstr=[stability>=TOL*eye(length(stability))]+[H2>=TOL*eye(length(H2))];
    options=sdpsettings('verbose',0,'solver','sedumi');
    J=optimize(LMIconstr,[trace(S)],options);
end
        
feas=J.problem;
L=double(L);
P=double(P);

K=L/P;
rho=max(abs(eig(F+G*K)));
norm_K = norm(K);

time_elapsed = toc;

if delta<1 && strcmp(control_strategy, 'Standard')
    text = [upper(control_decisions.ContStruc), ' ', upper(control_strategy), ' delta = ' num2str(delta), ', gamma = ', num2str(gamma)];
    if reduced_effort==1
        text = [upper(control_decisions.ContStruc), ' ',upper(control_strategy), ' delta = ' num2str(delta), ', gamma = ', num2str(gamma), ', reduced effort'];
    end
else
    text = [upper(control_decisions.ContStruc), ' ',upper(control_strategy)];
end

settling_time = -4/log(rho);
if strcmp(control_decisions.text, 'on')
    disp(text);
    disp(strcat('   Control gain: ', num2str(norm_K)));
    disp(['   Time settling: ', num2str(settling_time)]);
end

if strcmp(control_decisions.plot, 'on')
    %sim_free(F+G*K, round(settling_time) , x0, 'discrete', text)

    
   Phi = sim_free(F+G*K, 30 , x0, 'discrete', text)
end

if feas==0
    disp(['completely feasible', newline])
else
    disp(['the could be some problem in the solution of the optimal problem', newline])
end

if rho > 1
    disp(['Attention!! CL System is not asyntotically stable', newline]);
end

results.K = K;
results.fixedmodes = fm;
results.norm_K = norm_K;
results.settling_time = settling_time;
results.feasibility = feas;
results.time_elapsed = time_elapsed;
results.poles= eig(F+G*K);


conclusion_dt = evalin('base', 'conclusion_dt');
if isempty(conclusion_dt)
    conclusion_dt = [newline, 'DISCRETE TIME', newline, 'norm K  ', 'sett_time   ', 'feas   ', 'time     ','Phi-index     ', 'controller', newline];
end


new_conclusion = [num2str(norm_K, '%03.2f'), '    ', num2str(settling_time, '%03.2f'), '       ', ...
    num2str(feas, '%03.2f'), '   ', num2str(time_elapsed, '%03.2f'), '     ', num2str(Phi), '     ', text, newline];

conclusion_dt = [conclusion_dt, new_conclusion];

assignin('base', 'conclusion_dt', conclusion_dt);

disp(conclusion_dt)