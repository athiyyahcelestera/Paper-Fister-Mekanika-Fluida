"""Membuat semua gambar paper dari berkas di data/. Jalankan: python plot_semua.py
Jalankan setelah infus_model.py (dan validasi_infus.m untuk Gambar 3). Keluaran: figures/*.png"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("figures", exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.grid": True,
                     "grid.alpha": .25, "axes.linewidth": .9})
ti = np.loadtxt("data/titik.dat");  ku = np.loadtxt("data/kurva.dat")
wa = np.loadtxt("data/waktu.dat");  ba = np.loadtxt("data/batas.dat")
ja = np.loadtxt("data/jarum.dat");  va = np.loadtxt("data/validasi.dat")
UKURAN = (7, 4.3)

def simpan(fig, nama):
    fig.tight_layout(); fig.savefig(f"figures/{nama}.png", dpi=200); plt.close(fig)

# Gambar 3: validasi silang Python vs MATLAB
f, a = plt.subplots(figsize=UKURAN)
a.plot(va[:, 0], va[:, 1], color="#9b30d9", lw=1.6, label="Python (RK4)")
a.plot(va[:, 0], va[:, 2], "o", ms=3.5, color="#1b9e77", label="MATLAB (ode45)")
a.set_xlabel("Waktu (jam)"); a.set_ylabel("Debit Q (mL/jam)"); a.legend(loc="upper right")
simpan(f, "validasi")

# Gambar 4: regresi linear berbobot
f, a = plt.subplots(figsize=UKURAN)
a.errorbar(ti[:, 0], ti[:, 1], yerr=ti[:, 2], fmt="o", ms=4, capsize=2, color="#1f4fbf", label="Data uji ($Q\\pm u$)")
a.plot(ku[:, 0], ku[:, 3], color="#d95f02", lw=1.5, label="Regresi linear berbobot")
a.set_xlabel("Tinggi cairan h (m)"); a.set_ylabel("Debit Q (mL/jam)"); a.set_ylim(0, 140); a.legend(loc="upper left")
simpan(f, "linearisasi")

# Gambar 5: perbandingan model
f, a = plt.subplots(figsize=UKURAN)
a.plot(ku[:, 0], ku[:, 1], color="#1b9e77", lw=1.6, label="Linear (Hagen-Poiseuille)")
a.plot(ku[:, 0], ku[:, 2], "--", color="#d95f02", lw=1.6, label="Non-linear (+ rugi minor)")
a.errorbar(ti[:, 0], ti[:, 1], yerr=ti[:, 2], fmt="o", ms=3.5, capsize=2, color="#1f4fbf", label="Data uji")
a.set_xlabel("Tinggi cairan h (m)"); a.set_ylabel("Debit Q (mL/jam)"); a.set_ylim(0, 140); a.legend(loc="upper left")
simpan(f, "perbandingan")

# Gambar 6: batas validasi model linear
f, a = plt.subplots(figsize=UKURAN)
a.loglog(ba[:, 0], ba[:, 1], color="#d95f02", lw=1.6, label="Galat relatif")
a.axhline(1, ls="--", color="#c0392b", lw=1.2, label="Ambang 1%")
a.set_xlabel("Debit non-linear Q (mL/jam)"); a.set_ylabel("Galat model linear (%)")
a.legend(loc="upper left"); a.grid(True, which="both", alpha=.2)
simpan(f, "batas_validasi")

# Gambar 7: pengosongan botol
f, a = plt.subplots(figsize=UKURAN)
a.plot(wa[:, 0], wa[:, 1], "--", color="#7f7fbf", lw=1.4, label="Asumsi debit konstan")
a.plot(wa[:, 0], wa[:, 2], color="#d95f02", lw=1.6, label="RK4 (tinggi cairan turun)")
a.set_xlabel("Waktu (jam)"); a.set_ylabel("Debit Q (mL/jam)"); a.set_ylim(80, 104); a.legend(loc="upper right")
simpan(f, "pengosongan")

# Gambar 8: variasi ukuran jarum
f, a = plt.subplots(figsize=UKURAN)
for i, (warna, nama) in enumerate(zip(["#9b30d9", "#1b9e77", "#4fb3e8", "#e6a100"], ["18G", "20G", "22G", "24G"])):
    a.loglog(ja[:, 0], ja[:, i + 1], color=warna, lw=1.5, label=nama)
a.set_xlabel("Hambatan klem (Pa s/m$^{3}$)"); a.set_ylabel("Debit Q (mL/jam)")
a.legend(loc="upper right"); a.grid(True, which="both", alpha=.2)
simpan(f, "variasi_jarum")
print("Selesai: 6 gambar di figures/")
