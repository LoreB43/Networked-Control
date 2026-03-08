clear
close all
clc

run('MAT05MultiareaPowerSystem.m')

%% Parameters

D = zeros(size(C, 1), size(B, 2)); 
N = 5;
h = 1; % Sampling time in seconds

%% Create continuous-time state-space model
sys_ct = ss(A, B, C, D);
sys_dt = c2d(sys_ct, h);

A_d = sys_dt.A;
B_d = sys_dt.B;
C_d = sys_dt.C;
D_d = sys_dt.D;

%% Eigenvalues computation
eigenvalues(A, 'continuos')
eigenvalues(A_d, 'discrete')

%% Define control structures and compute fixed modes for centralized control

% Centralized Control
N = size(A, 1); % Number of states
M = size(B, 2); % Number of inputs
P = size(C, 1); % Number of outputs

% Adjust the block sizes based on the actual system structure
m = [1, 1, 1, 1, 1]; % Number of inputs for each area
p = [4, 4, 4, 4, 4]; % Number of states for each area

% Total dimensions for K matrix
m_tot = sum(m);
p_tot = sum(p);

ContStruc = ones(m_tot,p_tot); % Centralized control: all entries in K can be non-zero

converged = false;
max_iterations = 100; % Limit iterations to avoid infinite loop
iteration = 0;

% Initialize the set of fixed modes, rounding for numerical stability
rounding_decimal = 3; % You can adjust this if needed
FM_ct = round(eig(A), rounding_decimal); % Initial fixed modes (open-loop eigenvalues)

while ~converged && iteration < max_iterations
    iteration = iteration + 1;

    % Generate a random matrix K compatible with the centralized control structure
    K_ct = zeros(m_tot, p_tot); % Initialize K with zeros
    m_inc = 0;
    for i = 1:length(m)
        p_inc = 0;
        for j = 1:length(p)
            if ContStruc(m_inc + 1:m_inc + m(i), p_inc + 1:p_inc + p(j)) ~= 0
                K_ct(m_inc + 1:m_inc + m(i), p_inc + 1:p_inc + p(j)) = randn(m(i), p(j));
            end
            p_inc = p_inc + p(j);
        end
        m_inc = m_inc + m(i);
    end

    % Compute eigenvalues of A + B * K * C
    eigABKC_ct = round(eig(A + B * K_ct * C), rounding_decimal);

    % Update fixed modes
    new_FM_ct = intersect(FM_ct, eigABKC_ct);

    % Check if fixed modes have converged
    if isequal(FM_ct, new_FM_ct)
        converged = true;
    else
        FM_ct = new_FM_ct; % Update FM for next iteration
    end
end
% Check if there are no fixed modes
if isempty(FM_ct)
    disp('The centralized system has NO fixed modes.');
else
    disp('The centralized system HAS fixed modes0');
    disp('The final fixed modes for centralized control are:');
    disp(FM_ct);

end



% Compute fixed modes for discrete-time system
converged = false;
iteration = 0;

% Initialize the set of fixed modes, rounding for numerical stability (discrete-time)
FM_dt = round(eig(A_d), rounding_decimal); % Initial fixed modes (open-loop eigenvalues)

while ~converged && iteration < max_iterations
    iteration = iteration + 1;

    % Generate a random matrix K compatible with the centralized control structure
    K_dt = zeros(m_tot, p_tot); % Initialize K with zeros
    m_inc = 0;
    for i = 1:length(m)
        p_inc = 0;
        for j = 1:length(p)
            if ContStruc(m_inc + 1:m_inc + m(i), p_inc + 1:p_inc + p(j)) ~= 0
                K_dt(m_inc + 1:m_inc + m(i), p_inc + 1:p_inc + p(j)) = randn(m(i), p(j));
            end
            p_inc = p_inc + p(j);
        end
        m_inc = m_inc + m(i);
    end

    % Compute eigenvalues of A_d + B_d * K * C_d
    eigABKC_dt = round(eig(A_d + B_d * K_dt * C_d), rounding_decimal);

    % Update fixed modes
    new_FM_dt = intersect(FM_dt, eigABKC_dt);

    % Check if fixed modes have converged
    if isequal(FM_dt, new_FM_dt)
        converged = true;
    else
        FM_dt = new_FM_dt; % Update FM for next iteration
    end
end

% Check if there are no fixed modes (discrete-time)
if isempty(FM_dt)
    disp('The discrete-time centralized system has NO fixed modes.');
else
    disp('The discrete-time centralized system HAS fixed modes.');
    disp('The final fixed modes for centralized control are:');
    disp(FM_dt);
end



%%
N =5;


ntot=size(A,1);

yalmip clear

if ContStruc==ones(m_tot,p_tot)
    % Centralized design
    Y=sdpvar(ntot);
    L=sdpvar(m_tot,ntot);
else
    % Decentralized/distributed design
    Y=[];
    L=sdpvar(m_tot,ntot);
    minc=0;
    for i=1:m_tot
        Y=blkdiag(Y,sdpvar(n(i)));
        ninc=0;
        for j=1:p_tot
            if ContStruc(i,j)==0
                L(minc+1:minc+m(i),ninc+1:ninc+n(j))=zeros(m(i),n(j));
            end
            ninc=ninc+n(j);
        end
        minc=minc+m(i);
    end  
end

LMIconstr=[Y*A'+A*Y+B*L+L'*B'<=-1e-2*eye(ntot)]+[Y>=1e-2*eye(ntot)];
options=sdpsettings('solver','sedumi');
J=optimize(LMIconstr,[],options);
feas=J.problem;
L=double(L);
Y=double(Y);

K=L/Y;
rho=max(real(eig(A+B*K)));

