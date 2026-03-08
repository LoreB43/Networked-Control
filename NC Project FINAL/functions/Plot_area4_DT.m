step=1;
Xfree = zeros(20,10*(1/step)+1);
k=1;
for i = 0:step:20
    Xfree(1:20,k) = F^i*x0;
    k = k+1;
end
   
% Plot the results
figure


plot(0:step:20,Xfree(17:20,:), 'LineWidth', 1.5)
grid on
title('Area  4');
legend('dTheta', 'dOmega', 'dPm','dPv')
title('Area  4')
xlabel('time [s]', 'FontSize', 14, 'Interpreter','latex')


%% CENTRALIZED
step=1;
Xfree = zeros(20,10*(1/step)+1);
k=1;
F_c1=F+G*DTresults_c1.K;
for i = 0:step:20
    Xfree(1:20,k) = F_c1^i*x0;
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
step=1;
Xfree = zeros(20,10*(1/step)+1);
k=1;
F_cnorm=F+G*DTresults_cnorm.K;
for i = 0:step:20
    Xfree(1:20,k) = F_cnorm^i*x0;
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
step=1;
Xfree = zeros(20,10*(1/step)+1);
k=1;
F_d1=F+G*DTresults_d1.K;
for i = 0:step:20
    Xfree(1:20,k) = F_d1^i*x0;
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
step=1;
Xfree = zeros(20,10*(1/step)+1);
k=1;
F_dnorm=F+G*DTresults_dnorm.K;
for i = 0:step:20
    Xfree(1:20,k) = F_dnorm^i*x0;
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
step=1;
Xfree = zeros(20,10*(1/step)+1);
k=1;
F_star=F+G*DTresults_star.K;
for i = 0:step:20
    Xfree(1:20,k) = F_star^i*x0;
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
step=1;
Xfree = zeros(20,10*(1/step)+1);
k=1;
F_string=F+G*DTresults_string.K;
for i = 0:step:20
    Xfree(1:20,k) = F_string^i*x0;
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