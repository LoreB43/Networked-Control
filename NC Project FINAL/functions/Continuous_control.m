function results = Continuous_control(system_data, x0, control)
% Continuous_control - computes the continuous time control system matrix K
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
% results: it is a struct composed by:
%           K: the matrix for the feedback control F_CL=(F+B*K)
%           fm: possible fixed modes for the ContStruc used
%           norm_K: the norm of the matrix K (indicated the control use)
%           settling_time: time to reach the equilibrium
%           feas: if it returnes 0 the optimization problem is feasible and it
%                   doesn't encounter any problem 
%           time_elapsed: it is the time elapsed to solve the optimization problem (
%                   introduced for solution comparison)





%% Initialize the Contralized problem

% System matrixes
sys_matrix = system_data.sys_matrix;
A = sys_matrix{1};
B = sys_matrix{2};
C = sys_matrix{3};
D = sys_matrix{4};

N = system_data.N;
m = system_data.m;
p = system_data.p;

% Control Decisions

alpha = control.alpha;
theta = control.theta;
a_l = control.a_l;
a_y = control.a_y;

Q = control.Q;


R = control.R;

TOL = control.TOL; % tollerance for the description of the constraints
control_strategy = control.control_strategy; % Standard or H2 Norm
reduced_effort = control.reduced_effort;

if strcmp(control.ContStruc, 'Centralized')
    ContStruc = ones(N,N);
elseif strcmp(control.ContStruc, 'Decentralized')
    ContStruc = diag(ones(N,1));
elseif strcmp(control.ContStruc, 'Bidir string')
    ContStruc = diag(ones(N, 1)) | diag(ones(N-1, 1), -1) | diag(ones(N-1, 1), 1);
elseif strcmp(control.ContStruc, 'Bidir star')
    ContStruc = diag(ones(N, 1));
    ContStruc(1, :) = ones(size(ContStruc(1, :)));
    ContStruc(:, 1) = ones(size(ContStruc(:, 1)));
else
    disp('ContStruc errata')
end

[Y,L,A,ntot] = LMI_matrices(A,N,ContStruc,m,p); % rewrite the form for the solver
options = sdpsettings('verbose', 0, 'solver','sedumi');
stability = Y*A'+A*Y+B*L+L'*B';

%% Compute fixed modes for continuous time

[fm] = fixed_modes(A,B,C,N,ContStruc,3,m,p);

if isempty(fm)
    if strcmp(control.fixedmodes, 'on')
        disp(['The ' control.ContStruc ' system has NO fixed modes.' newline]);
    end
else
    disp(['The ' control.ContStruc ' system HAS fixed modes' newline]);
    disp(['The final fixed modes for ' control.ContStruc ' control are:' newline]);
    disp(fm);
end



%% Static state-feedback standard controller
tic
if strcmp(control_strategy, 'Standard')
    
    if reduced_effort==0
        % Enforcing the poles to be lower than alpha
        if theta==pi/2
            LMIconstr = [stability+2*alpha*Y<=-TOL*eye(ntot)]+[Y>=TOL*eye(ntot)];
            J = optimize(LMIconstr,[],options);

        else
            Md=[sin(theta)*(A*Y+Y*A'+B*L+L'*B') cos(theta)*(A*Y-Y*A'+B*L-L'*B'); 
                cos(theta)*(Y*A'-A*Y+L'*B'-B*L) sin(theta)*(A*Y+Y*A'+B*L+L'*B')];
            LMIconstr = [stability+2*alpha*Y<=-TOL*eye(ntot)]+[Y>=TOL*eye(ntot)]+[Md<=-TOL*eye(2*ntot)];
            J = optimize(LMIconstr,[],options);
        end

        
    
    elseif reduced_effort==1
        % reduce the effort of the control gain
        ky = sdpvar(1);
        kl = sdpvar(1);
        kl_const = [kl*eye(ntot), L';
            L, eye(N)];
        ky_const = [ky*eye(ntot), eye(ntot); 
            eye(ntot), Y];
        % Compute the cost function
        if theta==pi/2
            LMIconstr = [stability+2*alpha*Y<=-TOL*eye(ntot)]+[Y>=TOL*eye(ntot)]+...
            [kl_const>=TOL*eye(ntot+N)]+[ky_const>=TOL*eye(2*ntot)];
            J = optimize(LMIconstr,[a_l*kl+a_y*ky],options);

        else
            Md=[sin(theta)*(A*Y+Y*A'+B*L+L'*B') cos(theta)*(A*Y-Y*A'+B*L-L'*B'); 
                cos(theta)*(Y*A'-A*Y+L'*B'-B*L) sin(theta)*(A*Y+Y*A'+B*L+L'*B')];
            LMIconstr = [stability+2*alpha*Y<=-TOL*eye(ntot)]+[Y>=TOL*eye(ntot)]+...
            [kl_const>=TOL*eye(ntot+N)]+[ky_const>=TOL*eye(2*ntot)]+[Md<=-TOL*eye(2*ntot)];
            J = optimize(LMIconstr,[a_l*kl+a_y*ky],options);
        end
    end
elseif strcmp(control_strategy, 'H2 norm')
    % Obtain the matrices for LMI
    % Introduce the constraints for the cost function
    C_h2=[sqrtm(Q); zeros(N,ntot)];
    D_h2=[zeros(ntot,N); sqrtm(R)];
    
    S=sdpvar(ntot+N);
    
    H2=[S C_h2*Y+D_h2*L;
        L'*D_h2'+Y*C_h2' Y];
    LMIconstr=[stability<=-TOL*eye(length(ntot))]+[H2>=TOL*eye(length(H2))];
    options=sdpsettings('verbose',0,'solver','sedumi');
    J=optimize(LMIconstr,[trace(S)],options);
end
        
feas=J.problem;
L=double(L);
Y=double(Y);

K=L/Y;
rho=max(real(eig(A+B*K)));
norm_K = norm(K);

time_elapsed=toc;

if alpha>0 && strcmp(control_strategy, 'Standard')
    text = [upper(control.ContStruc), ' ', upper(control_strategy), ' alpha = ' num2str(alpha), ', theta = ' num2str(rad2deg(theta)), '°'];
    if reduced_effort==1
        text = [upper(control.ContStruc), ' ',upper(control_strategy), ' alpha = ' num2str(alpha), ', theta = ' num2str(rad2deg(theta)),'°', ', reduced'];
    end
else
    text = [upper(control.ContStruc), ' ',upper(control_strategy)];
end
settling_time = -5/rho;

%text=['CT: ', text];
if strcmp(control.text, 'on')
    disp(text);
    disp(strcat('   Control gain: ', num2str(norm_K)));
    disp(['   Time settling: ', num2str(settling_time)]);
end

if strcmp(control.plot, 'on')
    %sim_free(A+B*K, round(settling_time) , x0, 'continuous', text)
       Phi = sim_free(A+B*K, 30 , x0, 'continuous', text)
end

if feas==0
    disp(['completely feasible', newline])
else
    disp(['the could be some problem in the solution of the optimal problem', newline])
end

if rho >= 0
    disp(['Attention!! CL System is not asyntotically stable', newline]);
end


results.K = K;
results.fixedmodes = fm;
results.norm_K = norm_K;
results.settling_time = settling_time;
results.feasibility = feas;
results.time_elapsed = time_elapsed;
results.poles= eig(A+B*K);

conclusion = evalin('base', 'conclusion');
if isempty(conclusion)
    conclusion = [newline, 'CONTINUOUS TIME', newline, 'norm K  ', 'sett_time   ', 'feas   ', 'time     ', 'Phi-index     ', 'controller', newline];
end


new_conclusion = [num2str(norm_K, '%03.2f'), '    ', num2str(settling_time, '%03.2f'), '       ', ...
    num2str(feas, '%03.2f'), '   ', num2str(time_elapsed, '%03.5f'), '     ',num2str(Phi), '     ', text, newline];

conclusion = [conclusion, new_conclusion];

assignin('base', 'conclusion', conclusion);

disp(conclusion)





