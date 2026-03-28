function plotFreq(measured_V_s, measured_V_o, measured_f, K_v, fL3dB, fH3dB)
measured_Kv = measured_V_o ./ measured_V_s;
Kv_3dB = K_v / sqrt(2);

figure('Position', [100, 100, 800, 500]);

loglog(measured_f, measured_Kv, '-bo', 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'b');
hold on;

loglog([min(measured_f) max(measured_f)], [abs(K_v) abs(K_v)], '--k', 'LineWidth', 1.5);

loglog(fL3dB, abs(Kv_3dB), 'rx', 'MarkerSize', 12, 'LineWidth', 2);
loglog(fH3dB, abs(Kv_3dB), 'rx', 'MarkerSize', 12, 'LineWidth', 2);

grid on;
grid minor;
set(gca, 'FontSize', 12, 'FontName', 'Times New Roman'); % Czcionka pasująca do LaTeXa
xlabel('Częstotliwość f [Hz]', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Moduł wzmocnienia |v_o/v_s| [V/V]', 'FontSize', 14, 'FontWeight', 'bold');

% Margines 20% na osi X (mnożenie zamiast dodawania)
xlim([min(measured_f) * 0.4, max(measured_f) * 1.6]);

% Margines na osi Y oparty na rzeczywistym wzmocnieniu (Kv) i teorii (K_v)
y_dol = min(measured_Kv) * 0.8; 
y_gora = max([max(measured_Kv), abs(K_v)]) * 1.2; 
ylim([y_dol, y_gora]);

legend('Pomiary', 'Wzmocnienie teoretyczne', 'Teoretyczne f_{3dB}', 'Location', 'south');
end