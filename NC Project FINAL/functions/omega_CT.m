%% Open Loop

step=0.01;
Xfree = zeros(20,10*(1/step)+1);
k=1;
for i = 0:step:20
    Xfree(1:20,k) = expm(A*i)*x0;
    k = k+1;
end
% % Plot the results
% figure
% 
% for i:4:20
% plot(0:step:20,Xfree(13:16,:), 'LineWidth', 1.5)
% grid on
% title('Area  4');
% legend('dTheta', 'dOmega', 'dPm','dPv')
% ylim([-2, 0.5])
% xlabel('time [s]', 'FontSize', 14, 'Interpreter','latex')

figure;
k = 1;
for i = 2:4:20
    subplot(3, 2, k)
    plot(0:step:20, Xfree(i, :))
    grid on
    title(['Area ', num2str(k)]);
    xlabel('time [s]');
    ylim([-0.1, 0.1]);
    
    legend('dOmega');
    k = k + 1;
end
sgtitle('Omega Open Loop', 'FontWeight', 'bold');

%% Decentralized

step=0.01;
Xfree = zeros(20,10*(1/step)+1);
k=1;
A_d1=A+B*results_d1.K;
for i = 0:step:20
    Xfree(1:20,k) = expm(A_d1*i)*x0;
    k = k+1;
end
figure;
k = 1;
for i = 2:4:20
    subplot(3, 2, k)
    plot(0:step:20, Xfree(i, :))
    grid on
    title(['Area ', num2str(k)]);
    xlabel('time [s]');
    ylim([-0.1, 0.1]);
    
    legend('dOmega');
    k = k + 1;
end
sgtitle('Omega Decentralized Standard', 'FontWeight', 'bold');

%% Decentralized H2

step=0.01;
Xfree = zeros(20,10*(1/step)+1);
k=1;
A_dnorm=A+B*results_dnorm.K;
for i = 0:step:20
    Xfree(1:20,k) = expm(A_dnorm*i)*x0;
    k = k+1;
end

figure;
k = 1;
for i = 2:4:20
    subplot(3, 2, k)
    plot(0:step:20, Xfree(i, :))
    grid on
    title(['Area ', num2str(k)]);
    xlabel('time [s]');
    ylim([-0.1, 0.1]);
    
    legend('dOmega');
    k = k + 1;
end
sgtitle('Omega Decentralized H2 Norm', 'FontWeight', 'bold');