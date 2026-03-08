function dt_constraint(control, results)

gamma = -control.gamma;  % Centro della circonferenza
delta = control.delta;  % Raggio della circonferenza

% Estrarre i poli del sistema
poles = results.poles;

% Estrazione delle parti reali e immaginarie dei poli
re_poli = real(poles);
im_poli = imag(poles);

% Creare la figura
figure;

% Tracciare i poli
scatter(re_poli, im_poli, 'filled', 'MarkerFaceColor', 'b');
hold on;

% Tracciare la circonferenza con centro in gamma e raggio delta
theta = linspace(0, 2*pi, 100);
x_circolo = real(gamma) + delta * cos(theta);  % Componente reale del cerchio
y_circolo = imag(gamma) + delta * sin(theta);  % Componente immaginaria del cerchio

x_unitcircolo = cos(theta);  % Componente reale del cerchio
y_unitcircolo = sin(theta);

plot(x_circolo, y_circolo, 'r--', 'LineWidth', 1.5);  % Cerchio rosso tratteggiato

plot(x_unitcircolo, y_unitcircolo, 'b--', 'LineWidth', 1.5);
% Aggiungere etichette e titolo
xlabel('Real Part');
ylabel('Imaginary Part');
title('Poles Representation');
grid on;
axis equal;

% Impostazioni degli assi per un migliore adattamento
% xlim([min(re_poli) - delta, max(re_poli) + delta]);
% ylim([min(im_poli) - delta, max(im_poli) + delta]);

xlim([-1 1]);
ylim([-1 1]);

% Visualizzare il centro della circonferenza (gamma)
plot(real(gamma), imag(gamma), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 5);

% Dettagli del grafico
legend('Poles', 'Disk Contraint', 'Unit Circle', 'Location', 'Best');
hold off;


