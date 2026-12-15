"""GUI simulasi infus. Jalankan: python src/infus_gui.py"""
import tkinter as tk
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

def simulasi(h0, klem, rj_mm, jam=8):
    rho, mu, g, Pv, K, Ab = 1000, 0.90e-3, 9.81, 1333, 2, 5e-3
    rj = rj_mm * 1e-3
    R = 8*mu*1.5/(np.pi*1.5e-3**4) + 8*mu*0.038/(np.pi*rj**4) + klem*1e11
    beta = K*rho/(2*(np.pi*rj**2)**2)
    def Q(h):
        dP = max(rho*g*h - Pv, 0)
        return 2*dP/(R + np.sqrt(R*R + 4*beta*dP))
    t, h, V, dt = [0], h0, 500e-6, 30
    q = [Q(h0)*3.6e9]
    while V > 0 and t[-1] < jam*3600:
        k1 = Q(h); k2 = Q(h - dt*k1/(2*Ab)); k3 = Q(h - dt*k2/(2*Ab)); k4 = Q(h - dt*k3/Ab)
        dV = dt*(k1 + 2*k2 + 2*k3 + k4)/6
        h -= dV/Ab; V -= dV
        t.append(t[-1] + dt); q.append(Q(h)*3.6e9)
    return np.array(t)/3600, np.array(q), V <= 0

root = tk.Tk(); root.title("Simulasi Infus Gravitasi")
fig = Figure(figsize=(7, 4)); ax = fig.add_subplot()
kanvas = FigureCanvasTkAgg(fig, root); kanvas.get_tk_widget().pack(fill="both", expand=True)
info = tk.Label(root)

def gambar(_=None):
    t, q, habis = simulasi(s_h.get(), s_k.get(), s_r.get())
    ax.clear(); ax.plot(t, q); ax.grid(True)
    ax.set_xlabel("Waktu (jam)"); ax.set_ylabel("Debit (mL/jam)")
    info.config(text=f"Debit awal {q[0]:.1f} mL/jam | " +
                (f"botol habis {t[-1]:.2f} jam" if habis else "belum habis dalam 8 jam"))
    kanvas.draw()

def geser(teks, a, b, res, awal):
    s = tk.Scale(root, label=teks, from_=a, to=b, resolution=res, orient="horizontal")
    s.set(awal); s.config(command=gambar); s.pack(fill="x")
    return s

s_h = geser("Tinggi cairan h (m)", 0.4, 1.2, 0.05, 1.0)
s_k = geser("Hambatan klem (x1e11 Pa s/m3)", 0.5, 6, 0.1, 3.0)
s_r = geser("Jari-jari jarum (mm)", 0.155, 0.419, 0.001, 0.30)
info.pack(); gambar(); root.mainloop()
