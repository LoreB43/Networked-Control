%% Open Loop

step=0.01;
Xfree = zeros(20,10*(1/step)+1);
k=1;
for i = 0:step:20
    Xfree(1:20,k) = expm(A*i)*x0;
    k = k+1;
end
% Plot the results
figure


plot(0:step:20,Xfree(13:16,:), 'LineWidth', 1.5)
grid on
title('Area  4');
legend('dTheta', 'dOmega', 'dPm','dPv')
ylim([-2, 0.5])
xlabel('time [s]', 'FontSize', 14, 'Interpreter','latex')

%% CENTRALIZED
step=0.01;
Xfree = zeros(20,10*(1/step)+1);
k=1;
A_c1=A+B*results_c1.K;
for i = 0:step:20
    Xfree(1:20,k) = expm(A_c1*i)*x0;
    k = k+1;
end
% Plot the results
figure


plot(0:step:20,Xfree(13:16,:), 'LineWidth', 1.5)
grid on
title('Area  4');
legend('dTheta', 'dOmega', 'dPm','dPv')
ylim([-2, 0.5])
xlabel('time [s]', 'FontSize', 14, 'Interpreter','latex')
%% CENTRALIZED H2 NORM
step=0.01;
Xfree = zeros(20,10*(1/step)+1);
k=1;
A_cnorm=A+B*results_cnorm.K;
for i = 0:step:20
    Xfree(1:20,k) = expm(A_cnorm*i)*x0;
    k = k+1;
end
% Plot the results
figure


plot(0:step:20,Xfree(13:16,:), 'LineWidth', 1.5)
grid on
title('Area  4');
legend('dTheta', 'dOmega', 'dPm','dPv')
ylim([-2, 0.5])
xlabel('time [s]', 'FontSize', 14, 'Interpreter','latex')
%% DECENTRALIZED 
step=0.01;
Xfree = zeros(20,10*(1/step)+1);
k=1;
A_d1=A+B*results_d1.K;
for i = 0:step:20
    Xfree(1:20,k) = expm(A_d1*i)*x0;
    k = k+1;
end
% Plot the results
figure


plot(0:step:20,Xfree(13:16,:), 'LineWidth', 1.5)
grid on
title('Area  4');
legend('dTheta', 'dOmega', 'dPm','dPv')
ylim([-2, 0.5])
xlabel('time [s]', 'FontSize', 14, 'Interpreter','latex')
%% DECENTRALIZED H2 NORM
step=0.01;
Xfree = zeros(20,10*(1/step)+1);
k=1;
A_dnorm=A+B*results_dnorm.K;
for i = 0:step:20
    Xfree(1:20,k) = expm(A_dnorm*i)*x0;
    k = k+1;
end
% Plot the results
figure


plot(0:step:20,Xfree(13:16,:), 'LineWidth', 1.5)
grid on
title('Area  4');
legend('dTheta', 'dOmega', 'dPm','dPv')
ylim([-2, 0.5])
xlabel('time [s]', 'FontSize', 14, 'Interpreter','latex')
%% BIDIR STAR
step=0.01;
Xfree = zeros(20,10*(1/step)+1);
k=1;
A_star=A+B*results_star.K;
for i = 0:step:20
    Xfree(1:20,k) = expm(A_star*i)*x0;
    k = k+1;
end
% Plot the results
figure


plot(0:step:20,Xfree(13:16,:), 'LineWidth', 1.5)
grid on
title('Area  4');
legend('dTheta', 'dOmega', 'dPm','dPv')
ylim([-2, 0.5])
xlabel('time [s]', 'FontSize', 14, 'Interpreter','latex')
%% BIDIR STRING
step=0.01;
Xfree = zeros(20,10*(1/step)+1);
k=1;
A_string=A+B*results_string.K;
for i = 0:step:20
    Xfree(1:20,k) = expm(A_string*i)*x0;
    k = k+1;
end
% Plot the results
figure


plot(0:step:20,Xfree(13:16,:), 'LineWidth', 1.5)
grid on
title('Area  4');
legend('dTheta', 'dOmega', 'dPm','dPv')
ylim([-2, 0.5])
xlabel('time [s]', 'FontSize', 14, 'Interpreter','latex')