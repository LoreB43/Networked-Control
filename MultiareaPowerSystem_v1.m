% Power Network system
% Marcello Farina, 19/12/2018
clear all
close all
clc
%%

H1=12;      H2=10;      H3=8;       H4=8;       H5=10;
R1=0.05;    R2=0.0625;  R3=0.08;    R4=0.08;    R5=0.05;
D1=0.7;     D2=0.9;     D3=0.9;     D4=0.7;     D5=0.86;
Tt1=0.65;   Tt2=0.4;    Tt3=0.3;    Tt4=0.6;    Tt5=0.8;
Tg1=0.1;    Tg2=0.1;    Tg3=0.1;    Tg4=0.1;    Tg5=0.15;

P12=0.001*4;  P21=P12;
P23=0.001*2;  P32=P23;
P34=0.001*2;  P43=P34;
P45=0.001*3;  P54=P45;
P25=0.001*3;  P52=P25;


A11=[   0                               1               0               0;
        -(1/(2*H1))*P12                 -D1/(2*H1)      1/(2*H1)        0;
        0                               0               -1/Tt1          1/Tt1;
        0                               -1/(R1*Tg1)     0               -1/Tg1];
    
A22=[   0                               1               0               0;
        -(1/(2*H2))*(P21+P25+P23)       -D2/(2*H2)      1/(2*H2)        0;
        0                               0               -1/Tt2          1/Tt2;
        0                               -1/(R2*Tg2)     0               -1/Tg2];
    
A33=[   0                               1               0               0;
        -(1/(2*H3))*(P32+P34)           -D3/(2*H3)      1/(2*H3)        0;
        0                               0               -1/Tt3          1/Tt3;
        0                               -1/(R3*Tg3)     0               -1/Tg3];
    
A44=[   0                               1               0               0;
        -(1/(2*H4))*(P43+P45)           -D4/(2*H4)      1/(2*H4)        0;
        0                               0               -1/Tt4          1/Tt4;
        0                               -1/(R4*Tg4)     0               -1/Tg4];
    
A55=[   0                               1               0               0;
        -(1/(2*H5))*(P52+P54)           -D5/(2*H5)      1/(2*H5)        0;
        0                               0               -1/Tt5          1/Tt5;
        0                               -1/(R5*Tg5)     0               -1/Tg5];

B1=[0 0 0 1/Tg1]';
B2=[0 0 0 1/Tg2]';
B3=[0 0 0 1/Tg3]';
B4=[0 0 0 1/Tg4]';
B5=[0 0 0 1/Tg5]';

A12=[   0   0   0   0;  P12/(2*H1)  0   0   0;  0   0   0   0;  0   0   0   0];
A13=zeros(4,4);
A14=zeros(4,4);
A15=zeros(4,4);
A21=[   0   0   0   0;  P21/(2*H2)  0   0   0;  0   0   0   0;  0   0   0   0];
A23=[   0   0   0   0;  P23/(2*H2)  0   0   0;  0   0   0   0;  0   0   0   0];
A24=zeros(4,4);
A25=[   0   0   0   0;  P25/(2*H2)  0   0   0;  0   0   0   0;  0   0   0   0];
A31=zeros(4,4);
A32=[   0   0   0   0;  P32/(2*H3)  0   0   0;  0   0   0   0;  0   0   0   0];
A34=[   0   0   0   0;  P34/(2*H3)  0   0   0;  0   0   0   0;  0   0   0   0];
A35=zeros(4,4);
A41=zeros(4,4);
A42=zeros(4,4);
A43=[   0   0   0   0;  P43/(2*H4)  0   0   0;  0   0   0   0;  0   0   0   0];
A45=[   0   0   0   0;  P45/(2*H4)  0   0   0;  0   0   0   0;  0   0   0   0];
A51=zeros(4,4);
A52=[   0   0   0   0;  P52/(2*H5)  0   0   0;  0   0   0   0;  0   0   0   0];
A53=zeros(4,4);
A54=[   0   0   0   0;  P54/(2*H5)  0   0   0;  0   0   0   0;  0   0   0   0];

C1=eye(4); 
C2=eye(4);
C3=eye(4);
C4=eye(4);
C5=eye(4);

% centralized model matrices:
    
A=[ A11 A12 A13 A14 A15;
    A21 A22 A23 A24 A25;
    A31 A32 A33 A34 A35;
    A41 A42 A43 A44 A45;
    A51 A52 A53 A54 A55];

B=blkdiag(B1,B2,B3,B4,B5);
C=blkdiag(C1,C2,C3,C4,C5);

D = zeros(size(C, 1), size(B, 2)); 
N = 5;

% Create continuous-time state-space model
sys_ct = ss(A, B, C, D);
h = 1; % Sampling time in seconds
sys_dt = c2d(sys_ct, h);
A_d = sys_dt.A;
B_d = sys_dt.B;
C_d = sys_dt.C;
D_d = sys_dt.D;


Continuous_eigenvalues = eig(A);

spectral_abscissa = max(real(Continuous_eigenvalues));

if spectral_abscissa < 0
    disp('The continuous-time system is open-loop asymptotically stable.');
else
    disp('The continuous-time system is NOT open-loop asymptotically stable.');
end

Discrete_eigenvalues = eig(A_d);
spectral_radius = max(abs(Discrete_eigenvalues));

if spectral_radius < 1
    disp('The discrete-time system is open-loop asymptotically stable.');
else
    disp('The discrete-time system is NOT open-loop asymptotically stable.');
end


% Define control structures and compute fixed modes for centralized control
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

