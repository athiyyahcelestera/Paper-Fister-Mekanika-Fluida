# Pemodelan dan Simulasi Laju Aliran pada Infus Gravitasi

Proyek Fisika Terapan (Mekanika Fluida), Teknik Instrumentasi ITS.

**Penyusun**
- Hasyidan Asyrof Mutahajjid (2042261041)
- Athiyyah Celeste Azura (2042261114)

**Dosen:** Ahmad Radhy, S.Si., M.Si.

## Struktur
- `src/` : simulasi Python (model dan GUI)
- `matlab/` : validasi silang hitungan
- `gnuplot/` : pembuat grafik
- `data/`, `figures/` : hasil simulasi
- `report/` : laporan (tex, pdf, referensi)

## Cara Menjalankan (dari folder utama)
1. `pip install -r requirements.txt`
2. `python src/infus_model.py`
3. Jalankan `matlab/validasi_infus.m` di MATLAB
4. `gnuplot gnuplot/plot_semua.gp`
5. `pdflatex -output-directory=report report/laporan_infus.tex`

## Catatan
Data uji bersifat sintetik (hasil simulasi), bukan pengukuran fisik.
