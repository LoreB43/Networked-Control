function ct_constraints(control, results)
% Parametri
% theta = pi/6; % Angolo in radianti, ad esempio 45 gradi
% alpha = 1;
alpha=control.alpha;
theta= control.theta;

poles=results.poles;
L=abs(floor(min(real(poles))));



% Estrarre le parti reali e immaginarie
re_poli = real(poles);
im_poli = imag(poles);

% Plot dei poli
figure;
scatter(re_poli, im_poli, 'filled');
xlabel('Real Part');
ylabel('Imaginary Part');
title('Poles Representation');
grid on;
axis equal;
xlim([-L max([max(re_poli), 1])]);
ylim([-L*tan(theta) L*tan(theta)]);

% Creazione dei punti per la semiretta sopra l'asse x
x1 = [0 -L ]; % Punti sulla semiretta
y1 = [0 L * tan(theta)];

% Creazione dei punti per la semiretta sotto l'asse x
x2 = [0 -L]; % Punti sulla semiretta
y2 = [0 -L * tan(theta)];

%asse verticale
x3 = [-alpha -alpha]; % Punti sulla semiretta
y3 = [L* tan(theta) -L * tan(theta)];

%asse verticale
x4 = [0 0]; % Punti sulla semiretta
y4 = [L* tan(theta) -L * tan(theta)];

% Plottare le semirette
% figure;
hold on;
plot(x1, y1, 'r', 'LineWidth', 1.2); % Semiretta sopra
plot(x2, y2, 'r', 'LineWidth', 1.2); % Semiretta sotto
plot(x3, y3, 'b', 'LineWidth', 1.2);
plot(x4, y4, '--g', 'LineWidth', 1.2);

legend('poles', 'theta', 'theta', 'alpha', 'y axis')
hold off;

% % Impostare gli assi
% axis equal;


% % Etichette e titolo
% xlabel('Asse X');
% ylabel('Asse Y');
% %title('Semirette simmetriche rispetto al asse X');
% grid on;
