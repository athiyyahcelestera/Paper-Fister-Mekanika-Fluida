"""Model dan simulasi infus gravitasi. Jalankan dari folder utama: python src/infus_model.py"""
import csv, os
import numpy as np

# ===== PARAMETER (nilai asumsi, ganti bila ada data/sumber) =====
rho, mu, g = 1000.0, 0.90e-3, 9.81      # kg/m3, Pa.s, m/s2
r_s, L_s = 1.5e-3, 1.5                  # jari-jari & panjang selang (m)
r_j, L_j = 0.30e-3, 0.038               # jarum 20G (m)
R_klem = 3.0e11                         # Pa.s/m3
P_v = 1333.0                            # Pa (10 mmHg)
K = 2.0                                 # koefisien rugi minor total
A_b = 5.0e-3                            # luas efektif botol (m2): 500 mL / 10 cm
V0, h0 = 500e-6, 1.0                    # m3, m
TPM = 20.0                              # tetes per mL
u_TPM = 0.05 * TPM / np.sqrt(3)         # toleransi 5%, distribusi persegi
u_res = 0.0                               # resolusi pewaktu diabaikan
JAM = 3.6e9                             # m3/s -> mL/jam
A_j = np.pi * r_j**2

def R_pipa(r, L, m=mu):
    return 8 * m * L / (np.pi * r**4)

def R_total(Rk=R_klem, rj=r_j, m=mu):
    return R_pipa(r_s, L_s, m) + R_pipa(rj, L_j, m) + Rk

def debit(h, R, beta):
    """Selesaikan rho*g*h - Pv = R*Q + beta*Q^2."""
    dP = np.maximum(rho * g * h - P_v, 0.0)
    return 2 * dP / (R + np.sqrt(R**2 + 4 * beta * dP))

beta = K * rho / (2 * A_j**2)
R = R_total()

def rk4(dt, T, R, beta):
    f = lambda h: -debit(h, R, beta) / A_b
    n = int(round(T / dt))
    h = np.empty(n + 1); h[0] = h0
    for i in range(n):
        k1 = f(h[i]); k2 = f(h[i] + dt*k1/2); k3 = f(h[i] + dt*k2/2); k4 = f(h[i] + dt*k3)
        h[i+1] = h[i] + dt*(k1 + 2*k2 + 2*k3 + k4)/6
    return np.arange(n + 1) * dt, h

def tulis(nama, header, kolom):
    np.savetxt(f"data/{nama}", np.column_stack(kolom), header=header, fmt="%.8g")

os.makedirs("data", exist_ok=True); os.makedirs("figures", exist_ok=True)

# ===== 1. Data: nyata bila ada, jika tidak sintetik =====
file_nyata = "data/pengukuran_eksperimen.csv"   # kolom: h_m,dt_s
sumber = file_nyata
if not os.path.exists(file_nyata):
    sumber = "data/data_uji_sintetik.csv"
    rng = np.random.default_rng(2026)
    with open(sumber, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["h_m", "dt_s"])
        for h in np.arange(0.4, 1.21, 0.1):
            dt0 = 1.0 / (debit(h, R, beta) * 1e6 * TPM)
            for dt in dt0 * (1 + rng.normal(0, 0.03, 20)):
                w.writerow([f"{h:.1f}", f"{dt:.6f}"])
print("Sumber data:", sumber)
d = np.loadtxt(sumber, delimiter=",", skiprows=1)
hs = np.unique(d[:, 0])
Q, uQ = [], []
for h in hs:
    dt = d[d[:, 0] == h, 1]
    q = 3600 / (dt.mean() * TPM)                       # mL/jam
    u_dt = np.hypot(dt.std(ddof=1) / np.sqrt(len(dt)), u_res)
    Q.append(q); uQ.append(q * u_dt / dt.mean())
Q, uQ = np.array(Q), np.array(uQ)

# ===== 2. Regresi berbobot Q = m h + c, ketidakpastian GUM =====
X = np.column_stack([hs, np.ones_like(hs)]); W = np.diag(1 / uQ**2)
cov = np.linalg.inv(X.T @ W @ X)
m, c = cov @ X.T @ W @ Q
chi2 = np.sum(((Q - m*hs - c) / uQ)**2) / (len(hs) - 2)
cov *= max(chi2, 1.0)
R_reg = rho * g / (m / JAM)
u_R = R_reg * np.hypot(np.sqrt(cov[0, 0]) / m, u_TPM / TPM)
Pv_reg = -c / m * rho * g
J = rho * g * np.array([c / m**2, -1 / m])
u_Pv = np.sqrt(J @ cov @ J)
R2 = 1 - np.sum((Q - m*hs - c)**2) / np.sum((Q - Q.mean())**2)
teori = debit(hs, R, beta) * JAM
tulis("titik.dat", "h Q uQ teori", [hs, Q, uQ, teori])
hh = np.linspace(0.3, 1.3, 101)
tulis("kurva.dat", "h linear nonlinear regresi", [hh, (rho*g*hh - P_v)/R*JAM, debit(hh, R, beta)*JAM, m*hh + c])
with open("data/tabel_data.tex", "w") as f:
    for row in zip(hs, Q, uQ, teori):
        f.write("%.1f & %.2f & %.2f & %.2f & %+.2f \\\\\n" % (*row, (row[1]/row[3]-1)*100))

# ===== 3. Eksperimen numerik 1: batas validitas model linear =====
Rk = np.logspace(np.log10(3e9), np.log10(6e11), 300)
Qn = debit(h0, R_total(Rk), beta); Ql = (rho*g*h0 - P_v) / R_total(Rk)
err = (Ql / Qn - 1) * 100
urut = np.argsort(Qn)
tulis("batas.dat", "Q galat", [Qn[urut]*JAM, err[urut]])
Q1 = np.interp(1.0, err[urut], Qn[urut]*JAM)
Re1 = rho * (Q1/JAM/A_j) * 2 * r_j / mu
with open("data/tabel_batas.tex", "w") as f:
    for q in [50, 100, 200, 300, 600, 1200]:
        qs = q / JAM
        e = beta*qs / ((rho*g*h0 - P_v - beta*qs**2)/qs) * 100
        re = rho * (qs/A_j) * 2 * r_j / mu
        f.write("%d & %.0f & %.2f \\\\\n" % (q, re, e))

# ===== 4. Pengosongan botol (RK4) =====
t, h = rk4(10.0, 8*3600, R, beta)
habis = np.argmax((h0 - h) * A_b >= V0)
t, h = t[:habis+1], h[:habis+1]
q = debit(h, R, beta)
ql = (rho*g*h0 - P_v)/R
tulis("waktu.dat", "t_jam Q_konstan Q_nonlinear V_sisa", [t/3600, np.full_like(t, ql*JAM), q*JAM, (V0 - (h0-h)*A_b)*1e6])
t_habis = np.interp(V0, (h0-h)*A_b, t)
t_konst = V0 / debit(h0, R, beta)

# ===== 5. Eksperimen numerik 2: variasi ukuran jarum =====
gauge = {18: 0.419e-3, 20: 0.30e-3, 22: 0.205e-3, 24: 0.155e-3}
Rkv = np.logspace(9, np.log10(1e12), 200)
kol = [Rkv]
for rj in gauge.values():
    b = K*rho/(2*(np.pi*rj**2)**2)
    kol.append(debit(h0, R_total(Rkv, rj), b)*JAM)
tulis("jarum.dat", "Rk G18 G20 G22 G24", kol)

# ===== 6. Verifikasi =====
def t_eksak(qa, qb):
    return A_b/(rho*g) * (R*np.log(qa/qb) + 2*beta*(qa - qb))
T_uji = 4*3600.0
with open("data/tabel_rk4.tex", "w") as f:
    for dt in [3600, 1800, 600, 60, 10]:
        tt, hn = rk4(dt, T_uji, R, beta)
        qe = debit(hn[-1], R, beta)
        e = abs(t_eksak(debit(h0, R, beta), qe) - T_uji) / T_uji
        f.write("%d & %.8f & %.2e \\\\\n" % (dt, hn[-1], e))
tt, hn = rk4(10.0, T_uji, R, 0.0)
hv = P_v/(rho*g)
h_an = hv + (h0-hv)*np.exp(-rho*g*tt/(R*A_b))
Vint = np.trapezoid(debit(hn, R, 0.0), tt) if hasattr(np, "trapezoid") else np.trapz(debit(hn, R, 0.0), tt)

# ===== Ringkasan =====
print(f"R_total model = {R:.4e} Pa.s/m3")
print(f"m = {m:.3f} +/- {cov[0,0]**0.5:.3f}; c = {c:.3f} +/- {cov[1,1]**0.5:.3f}; R2 = {R2:.6f}; chi2r = {chi2:.2f}")
print(f"R_reg = {R_reg:.4e} +/- {u_R:.2e}  (dev {(R_reg/R-1)*100:+.2f}%)")
print(f"Pv_reg = {Pv_reg:.0f} +/- {u_Pv:.0f} Pa")
print(f"Batas 1%: Q = {Q1:.0f} mL/jam, Re = {Re1:.0f}; galat maks = {err.max():.1f}%")
print(f"Q awal {q[0]*JAM:.2f}, Q akhir {q[-1]*JAM:.2f} mL/jam, turun {(1-q[-1]/q[0])*100:.2f}%")
print(f"t habis {t_habis/3600:.3f} jam vs debit konstan {t_konst/3600:.3f} jam, selisih {(t_habis-t_konst)/60:.1f} menit")
print(f"Verif analitik linear: max|dh| = {np.max(np.abs(hn-h_an)):.2e} m")
print(f"Konservasi volume: galat rel = {abs(Vint - (h0-hn[-1])*A_b)/Vint:.2e}")
