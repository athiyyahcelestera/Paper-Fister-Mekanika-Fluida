# Pemodelan dan Simulasi Laju Aliran pada Infus Gravitasi

Proyek Fisika Terapan (Mekanika Fluida), Teknik Instrumentasi ITS.

**Penyusun**
- Hasyidan Asyrof Mutahajjid (2042261041)
- Athiyyah Celeste Azura (2042261114)

**Dosen:** Ahmad Radhy, S.Si., M.Si.

## Tentang
Simulasi pengaruh tinggi cairan, bukaan klem, dan ukuran jarum terhadap debit infus gravitasi, menggunakan model Hagen-Poiseuille dan model non-linear dengan rugi minor.

## Isi
- `infus_model.py` : simulasi utama (RK4, regresi, ketidakpastian)
- `infus_gui.py` : simulasi interaktif
- `infus_matlab/validasi_infus.m` : validasi silang hitungan
- `gnuplot/plot_semua.gp` : pembuat grafik
- `data/`, `figures/` : hasil simulasi
- `PAPER.tex` : laporan

## Cara Menjalankan
1. `pip install numpy matplotlib`
2. `python infus_model.py`
3. Jalankan `infus_matlab/validasi_infus.m` di MATLAB
4. `gnuplot gnuplot/plot_semua.gp`

## Catatan
Data uji bersifat sintetik (hasil simulasi), bukan pengukuran fisik.
