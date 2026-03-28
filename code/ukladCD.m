m = struct();
%pomierzone dane (do podmiany na twoje z laboratorium)
m.v_in = 530e-3;
m.v_out = 400.7e-3;
m.v_out_R_in = 197.15e-3;
m.v_out_R_out = 227.28e-3;
m.fL3dB = 64;
m.fH3dB = 1300e3;
m.f_0 = sqrt(m.fL3dB * m.fH3dB);
m.BW = m.fH3dB - m.fL3dB;
m.K_u = m.v_out / m.v_in;
m.many_v_o = [213.74, 298.73, 339.93, 381.85, 395.15, 398.7, 399.55, 400.35, 400.55, 400.41, 400.91, 400.68, 399.32, 398.78, 397.65, 386.78, 357.53, 317.45, 260, 188.2];

%parametry tranzystorów i innych elemnentów układu CD
t = struct();
t.K_N = 309.15e-6;
t.V_T = 1.252;
t.C_DS = 11.42e-12;
t.C_GS = 8.99e-12;
t.C_GD = 1.93e-12;
t.R_GEN = 4.6e3;
t.R_BUF = 1e6;
t.C_BUF = 3e-12;
t.C_0 = 35e-12; % Pojemność unikalna dla układu CD
t.R_SZER = 306.5e3;
t.R_ROW = 3.142e3;
t.C_G = 9.17e-9;
t.C_S = 1.001e-6;
t.C_D = 100e-9;
t.R_G1 = 754.5e3;
t.R_G2 = 480.6e3;
t.R_S = 22.31e3;
t.R_D = Inf; % Brak rezystora w drenie
t.R_L = 13.35e3; % Unikalne RL dla układu CD
t.V_DD = 12;
t.freqs = [0.04, 0.07, 0.1, 0.2, 0.4, 0.7, 1, 2, 4, 7, 10, 20, 40, 100, 200, 400, 700, 1000, 1400, 2000];

%zamiana jednostek danych w macierzach
t.freqs = t.freqs .* 1e3;
m.many_v_o = m.many_v_o .* 1e-3;

% Liczenie punktu pracy
V_G = t.V_DD * t.R_G2 / (t.R_G1 + t.R_G2);
a = t.K_N * t.R_S;
b = 1 - 2 * t.K_N * t.R_S * t.V_T;
c = t.K_N * t.R_S * t.V_T^2 - V_G;
data = roots([a, b, c]);
V_GS = max(data);
I_D = t.K_N * (V_GS - t.V_T)^2;
g_m = 2 * sqrt(t.K_N * I_D);

% Drukowanie punktu pracy
fprintf('ANALIZA PUNKTU PRACY\n');
fprintf('V_G: %.4f V\n', V_G);
fprintf('V_GS: %.4f V\n', V_GS);
fprintf('I_D: %.4f uA\n', I_D*1e6);
fprintf('g_m: %.4f uS\n', g_m*1e6);
fprintf('%s\n', repmat('-',1,20));
fprintf('\n');

% Analiza małosygnałowa
R_IN = par([t.R_G1, t.R_G2]);
R_OUT = par([t.R_S, 1 / g_m]);
R_obciazenia = par([t.R_S, t.R_L, t.R_BUF]);
K_u = (R_IN / (R_IN + t.R_GEN)) * (g_m * R_obciazenia) / (1 + g_m * R_obciazenia);

% Drukowanie analizy małosygnałowej
fprintf('ANALIZA MAŁOSYGNAŁOWA\n')
fprintf('R_IN: %.4f kOhm\n', R_IN*1e-3);
fprintf('R_OUT: %.4f kOhm\n', R_OUT*1e-3);
fprintf('K_u: %.4f V/V\n', K_u);
fprintf('%s\n', repmat('-',1,20));
fprintf('\n');

% Analizowanie wysokich częstotliwości
tau_H1 = t.C_GD * par([t.R_GEN, t.R_G1, t.R_G2]);
tau_H2 = (t.C_DS + t.C_0 + t.C_BUF) * par([1/g_m, t.R_S, t.R_L, t.R_BUF]);
tau_H3 = t.C_GS * (par([t.R_GEN, t.R_G1, t.R_G2]) + par([t.R_S, t.R_L, t.R_BUF])) / (1 + g_m * par([t.R_S, t.R_L, t.R_BUF]));
f_H3dB = 1 / (2*pi* (tau_H1 + tau_H2 + tau_H3));

% Drukowanie wysokich częstotliwości
fprintf('WYSOKIE CZĘSTOTLIWOŚCI\n')
fprintf('tau_H1: %.4f ns\n', tau_H1*1e9);
fprintf('tau_H2: %.4f ns\n', tau_H2*1e9);
fprintf('tau_H3: %.4f us\n', tau_H3*1e6);
fprintf('f_H3dB: %.4f kHz\n', f_H3dB*1e-3);
fprintf('%s\n', repmat('-',1,20));
fprintf('\n');

% Analizowanie niskich częstotliwości
tau_L1 = t.C_G * (t.R_GEN + par([t.R_G1, t.R_G2]));
tau_L2 = t.C_S * (par([1/g_m, t.R_S]) + par([t.R_L, t.R_BUF]));
f_L3dB = sqrt(1/(tau_L1^2)+1/(tau_L2^2)) / (2*pi);

% Drukowanie niskich częstotliwości
fprintf('NISKIE CZĘSTOTLIWOŚCI\n');
fprintf('tau_L1: %.4f ms\n', tau_L1*1e3);
fprintf('tau_L2: %.4f ms\n', tau_L2*1e3);
fprintf('f_L3dB: %.4f Hz\n', f_L3dB);
fprintf('%s\n', repmat('-',1,20));
fprintf('\n');

% Wyliczanie pomierzonych rezystancji wejściowych i wyjściowych
m.R_IN = m.v_out_R_in / (m.v_out - m.v_out_R_in) * t.R_SZER - t.R_GEN;
if(t.R_L ~= inf)
    m.R_OUT = (t.R_L * (1 - m.v_out / m.v_out_R_out) ) / (m.v_out / m.v_out_R_out - t.R_L / par([t.R_L, t.R_ROW]));
else
    m.R_OUT = t.R_ROW * ( (m.v_out / m.v_out_R_out) - 1 );
end

% Jeśli masz funkcję plotFreq, to ją wywołujemy
 plotFreq(m.v_in, m.many_v_o, t.freqs, K_u, f_L3dB, f_H3dB);

% Zapisujemy wszystkie wyniki do fileu .tex
file = fopen('resultsCD.tex', 'w');
fprintf(file, '\\NeedsTeXFormat{LaTeX2e}\n');
fprintf(file, '\\ProvidesPackage{resultsCD}\n\n');
fprintf(file, '\\newcommand{\\VGCD}{%s}\n', formatSI(V_G, 'V'));
fprintf(file, '\\newcommand{\\VGSCD}{%s}\n', formatSI(V_GS, 'V'));
fprintf(file, '\\newcommand{\\IDCD}{%s}\n', formatSI(I_D, 'A'));
fprintf(file, '\\newcommand{\\gmCD}{%s}\n', formatSI(g_m, 'A'));
fprintf(file, '\\newcommand{\\RINCD}{%s}\n', formatSI(R_IN, '\Omega'));
fprintf(file, '\\newcommand{\\ROUTCD}{%s}\n', formatSI(R_OUT, '\Omega'));
fprintf(file, '\\newcommand{\\mRINCD}{%s}\n', formatSI(m.R_IN, '\Omega'));
fprintf(file, '\\newcommand{\\mROUTCD}{%s}\n', formatSI(m.R_OUT, '\Omega'));
fprintf(file, '\\newcommand{\\KuCD}{%s}\n', formatSI(K_u, 'V/V'));
fprintf(file, '\\newcommand{\\tauHoneCD}{%s}\n', formatSI(tau_H1, 's'));
fprintf(file, '\\newcommand{\\tauHtwoCD}{%s}\n', formatSI(tau_H2, 's'));
fprintf(file, '\\newcommand{\\tauHthreeCD}{%s}\n', formatSI(tau_H3, 's'));
fprintf(file, '\\newcommand{\\tauLoneCD}{%s}\n', formatSI(tau_L1, 's'));
fprintf(file, '\\newcommand{\\tauLtwoCD}{%s}\n', formatSI(tau_L2, 's'));
fprintf(file, '\\newcommand{\\fHdBCD}{%s}\n', formatSI(f_H3dB, 'Hz'));
fprintf(file, '\\newcommand{\\fLdBCD}{%s}\n', formatSI(f_L3dB, 'Hz'));
fclose(file);
disp(m.R_OUT);