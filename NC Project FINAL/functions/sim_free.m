function Phi = sim_free(A, T, x0, time_domain, Title)

% Compute the free response of the states of the 5 Areas of the Power Network
% and calculate power transfer between areas over time.
% 
% Inputs:
% A: System dynamics matrix
% T: Simulation final time
% x0: Initial state vector
% time_domain: 'continuous' or 'discrete'
% Title: Title for the subplot
% system_data: Structure containing Pij values and system parameters

k = 1;
num_areas = 5;  % Number of areas
num_states = size(A, 1);     % Total number of states
num_connections = 5; % Number of inter-area connections

% Extract Pij from system_data
P12 =0.004;
P23 = 0.002;
P34 = 0.002;
P45 = 0.003;
P25 = 0.003;

% Connectivity matrix for reference
connections = [
    1, 2, P12;
    2, 3, P23;
    3, 4, P34;
    4, 5, P45;
    2, 5, P25
];

% Set up time step
if strcmp(time_domain, 'continuous')
    step = 0.01;
elseif strcmp(time_domain, 'discrete')
    step = 1;
else
    error('Invalid time domain. Choose "continuous" or "discrete".');
end

% Pre-allocate state trajectory storage
Xfree = zeros(num_states, T * (1 / step) + 1);
PowerTransfer = zeros(num_connections, T * (1 / step) + 1);

% Simulation loop
for i = 0:step:T
    % Compute system state evolution
    if strcmp(time_domain, 'continuous')
        Xfree(:, k) = expm(A * i) * x0;
    else
        Xfree(:, k) = A^i * x0;
    end

    % Extract Δθ for all areas (first element of each state group)
    Delta_theta = Xfree(1:4:end, k);

    % Compute power transfer ΔPtie_ij
    for j = 1:num_connections
        area_i = connections(j, 1);
        area_j = connections(j, 2);
        Pij_value = connections(j, 3);
        
        % Power transfer equation: ΔPtie_ij = Pij * (Δθi - Δθj)
        PowerTransfer(j, k) = Pij_value * (Delta_theta(area_i) - Delta_theta(area_j));
    end

    k = k + 1;
end


% Compute Phi-index
Phi = 0;
for k = 1:size(PowerTransfer, 2)
    for j = 1:num_connections
        Phi = Phi + abs(PowerTransfer(j, k)) * step;
    end
end
Phi = Phi / T;

% Display Phi-index
disp(['Phi-index for performance evaluation: ', num2str(Phi)]);

% Plot the states of the system
figure;
k = 1;
for i = 1:4:num_states
    subplot(3, 2, k)
    plot(0:step:T, Xfree(i:i+3, :))
    grid on
    title(['Area ', num2str(k)]);
    xlabel('time [s]');
    ylim([-2, 0.5]);
    legend('dTheta', 'dOmega', 'dPm', 'dPv');
    k = k + 1;
end
sgtitle(Title, 'FontWeight', 'bold');

% Plot Power Transfer
figure;
hold on;
time_vector = 0:step:T;
plot(time_vector, PowerTransfer', 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('Power Transfer (p.u.)');
ylim([-6e-5, 10e-5]);
legend({'P12', 'P23', 'P34', 'P45', 'P25'}, 'Location', 'Best');

sgtitle(Title, 'FontWeight', 'bold');
hold off;

end

