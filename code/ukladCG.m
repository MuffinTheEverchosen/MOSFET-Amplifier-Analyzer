m = struct();
%pomierzone dane
m.v_in = 64.93e-3;
m.v_out = 389.5e-3;
m.v_out_R_in = 274.5e-3;
m.v_out_R_out = 119.15e-3;

m.fL3dB = 24;
m.fH3dB = 240e3;
m.f_0 = sqrt(m.fL3dB * m.fH3dB);
m.BW = m.fH3dB - m.fL3dB;
m.K_u = m.v_out / m.v_in;
m.many_v_o = [332.6, 366.62, 377.56, 385.8, 388.05, 388.75, 388.8, 389.1, 389.25, 389.05, 389.45, 388.7, 384.05, 358.22, 296.95, 196.05, 120.12, 82.35, 54.86, 32.7];

%parametry tranzystorów i innych elemnentów układów
t = struct();
t.K_N = 323.46e-6;
t.V_T = 1.264;
t.C_DS = 12.36e-12;
t.C_GS = 9.74e-12;
t.C_GD = 1.84e-12;
t.R_GEN = 4.6e3;
t.R_BUF = 1e6;
t.C_BUF = 3e-12;
t.C_0 = NaN;
t.R_SZER = 2.87e3;
t.R_ROW = 20.49e3;
t.C_G = 9.2e-9;
t.C_S = 0.98e-6;
t.C_D = 100e-9;
t.R_G1 = 755.5e3;
t.R_G2 = 481.3e3;
t.R_S = 22.26e3;
t.R_D = 46.83e3;
t.R_L = Inf;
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
R_IN = par([t.R_S, 1 / g_m]);
R_OUT = t.R_D;

K_u = R_IN / ( R_IN + t.R_GEN ) * g_m * par([t.R_D, t.R_L, t.R_BUF]);

% Drukowanie analizy małosygnałowej

fprintf('ANALIZA MAŁOSYGNAŁOWA\n')
fprintf('R_IN: %.4f kOhm\n', R_IN*1e-3);
fprintf('R_OUT: %.4f kOhm\n', R_OUT*1e-3);
fprintf('K_u: %.4f V/V\n', K_u);
fprintf('%s\n', repmat('-',1,20));
fprintf('\n');

% Analizowanie wysokich częstotliwości

%K = -g_m * par([t.R_D, t.R_L, t.R_BUF]);

%C_M1 = t.C_GD * (1 - K);
%C_M2 = t.C_GD * (1 - 1/K);

tau_H1 = t.C_GS * par([t.R_GEN, t.R_S, 1 / g_m]);
tau_H2 = (t.C_GD + t.C_BUF) * par([t.R_D, t.R_L, t.R_BUF]);
tau_H3 = t.C_DS * (par([t.R_GEN, t.R_S]) + par([t.R_D, t.R_L, t.R_BUF]))/(1 + g_m * par([t.R_GEN, t.R_S]));

f_H3dB = 1 / (2*pi* (tau_H1 + tau_H2 + tau_H3));

% Drukowanie wysokich częstotliwości

fprintf('WYSOKIE CZĘSTOTLIWOŚCI\n')
%fprintf('K: %.4f \n', K);
%fprintf('C_M1: %.4f pK\n', C_M1*1e12);
%fprintf('C_M2: %.4f pK\n', C_M2*1e12);
fprintf('tau_H1: %.4f ns\n', tau_H1*1e9);
fprintf('tau_H2: %.4f us\n', tau_H2*1e6);
fprintf('tau_H3: %.4f us\n', tau_H3*1e6);
fprintf('f_H3dB: %.4f kHz\n', f_H3dB*1e-3);
fprintf('%s\n', repmat('-',1,20));
fprintf('\n');

% Analizowanie niskich częstotliwości

tau_L1 = t.C_S * (t.R_GEN + par([t.R_S, 1 / g_m]));
tau_L2 = t.C_D * (t.R_D + par([t.R_L, t.R_BUF]));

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

plotFreq(m.v_in, m.many_v_o, t.freqs, K_u, f_L3dB, f_H3dB);

% Zapisujemy wszystkie wyniki do fileu .tex

file = fopen('resultsCG.tex', 'w');
fprintf(file, '\\NeedsTeXFormat{LaTeX2e}\n');
fprintf(file, '\\ProvidesPackage{results}\n\n');

fprintf(file, '\\newcommand{\\VG}{%s}\n', formatSI(V_G, 'V'));
fprintf(file, '\\newcommand{\\VGS}{%s}\n', formatSI(V_GS, 'V'));
fprintf(file, '\\newcommand{\\ID}{%s}\n', formatSI(I_D, 'A'));
fprintf(file, '\\newcommand{\\gm}{%s}\n', formatSI(g_m, 'A'));

fprintf(file, '\\newcommand{\\RIN}{%s}\n', formatSI(R_IN, '\Omega'));
fprintf(file, '\\newcommand{\\ROUT}{%s}\n', formatSI(R_OUT, '\Omega'));
fprintf(file, '\\newcommand{\\mRIN}{%s}\n', formatSI(m.R_IN, '\Omega'));
fprintf(file, '\\newcommand{\\mROUT}{%s}\n', formatSI(m.R_OUT, '\Omega'));
fprintf(file, '\\newcommand{\\Ku}{%s}\n', formatSI(K_u, 'V/V'));

%fprintf(file, '\\newcommand{\\K}{%s}\n', formatSI(K, 'V/V'));
%fprintf(file, '\\newcommand{\\CM1}{%s}\n', formatSI(C_M1, 'F'));
%fprintf(file, '\\newcommand{\\CM2}{%s}\n', formatSI(C_M2, 'F'));
fprintf(file, '\\newcommand{\\tauHone}{%s}\n', formatSI(tau_H1, 's'));
fprintf(file, '\\newcommand{\\tauHtwo}{%s}\n', formatSI(tau_H2, 's'));
fprintf(file, '\\newcommand{\\tauHthree}{%s}\n', formatSI(tau_H3, 's'));
fprintf(file, '\\newcommand{\\tauLone}{%s}\n', formatSI(tau_L1, 's'));
fprintf(file, '\\newcommand{\\tauLtwo}{%s}\n', formatSI(tau_L2, 's'));
%fprintf(file, '\\newcommand{\\tauL3}{%s}\n', formatSI(tau_L3, 's'));
fprintf(file, '\\newcommand{\\fHdB}{%s}\n', formatSI(f_H3dB, 'Hz'));
fprintf(file, '\\newcommand{\\fLdB}{%s}\n', formatSI(f_L3dB, 'Hz'));

fclose(file);

disp(m.R_OUT);