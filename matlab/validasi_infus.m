% Validasi silang: model dihitung ulang secara independen lalu dibandingkan
% dengan keluaran Python. Jalankan dulu: python src/infus_model.py
cd(fileparts(fileparts(mfilename('fullpath'))));
rho = 1000; mu = 0.90e-3; g = 9.81; Pv = 1333; K = 2; Ab = 5e-3; N = 20; JAM = 3.6e9;
rj = 0.30e-3;
Rp = @(r, L) 8*mu*L/(pi*r^4);
R = Rp(1.5e-3, 1.5) + Rp(rj, 0.038) + 3.0e11;
beta = K*rho/(2*(pi*rj^2)^2);
opsi = optimset('TolX', 1e-20);
debit = @(h) fzero(@(Q) R*Q + beta*Q.^2 - (rho*g*h - Pv), [0 1e-5], opsi);

% 1) Debit data uji dari data mentah
d = dlmread('data/data_uji_sintetik.csv', ',', 1, 0);
titik = dlmread('data/titik.dat', ' ', 1, 0);
Qm = arrayfun(@(h) 3600/(mean(d(abs(d(:,1)-h) < 1e-6, 2))*N), titik(:,1));
e1 = max(abs(Qm./titik(:,2) - 1));

% 2) Model non-linear (fzero)
kurva = dlmread('data/kurva.dat', ' ', 1, 0);
Qn = arrayfun(debit, kurva(:,1))*JAM;
e2 = max(abs(Qn./kurva(:,3) - 1));

% 3) Pengosongan botol (ode45, pembanding RK4)
w = dlmread('data/waktu.dat', ' ', 1, 0);
tw = w(:,1)*3600;
[~, h] = ode45(@(t, h) -debit(h)/Ab, tw(1:100:end), 1.0, odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
Qo = arrayfun(debit, h)*JAM;
Qpy = w(1:100:end, 3);
e3 = max(abs(Qo./Qpy - 1));

printf_ = @(s, e) fprintf('%-28s selisih maks = %.2e\n', s, e);
printf_('Debit data uji', e1); printf_('Model non-linear', e2); printf_('Pengosongan (ode45 vs RK4)', e3);

dlmwrite('data/validasi.dat', [tw(1:100:end)/3600, Qpy, Qo], 'delimiter', ' ', 'precision', '%.8g');

if exist('OCTAVE_VERSION', 'builtin'), alat = 'GNU Octave'; else, alat = 'MATLAB'; end
f = fopen('data/tabel_validasi.tex', 'w');
fprintf(f, 'Debit data uji & %.1e & %s \\\\\n', e1, alat);
fprintf(f, 'Model non-linear & %.1e & %s \\\\\n', e2, alat);
fprintf(f, 'Pengosongan botol & %.1e & %s \\\\\n', e3, alat);
fclose(f);
