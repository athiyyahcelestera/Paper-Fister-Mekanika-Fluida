# Jalankan dari folder utama: gnuplot gnuplot/plot_semua.gp
set terminal pngcairo size 1000,700 font "Arial,18" linewidth 2
set grid lc rgb "#dddddd"

set output "figures/linearisasi.png"
set xlabel "Tinggi cairan h (m)"; set ylabel "Debit Q (mL/jam)"; set key left top box
plot "data/titik.dat" u 1:2:3 w yerrorbars pt 7 lc rgb "#1f4e79" t "Data uji (Q ± u)", \
     "data/kurva.dat" u 1:4 w l lc rgb "#d35400" t "Regresi linear berbobot"

set output "figures/perbandingan.png"
plot "data/kurva.dat" u 1:2 w l lc rgb "#1b9e77" t "Linear (Hagen-Poiseuille)", \
     "" u 1:3 w l dt 2 lc rgb "#d35400" t "Non-linear (+ rugi minor)", \
     "data/titik.dat" u 1:2:3 w yerrorbars pt 7 lc rgb "#1f4e79" t "Data uji"

set output "figures/batas_validasi.png"
set logscale x; set xlabel "Debit non-linear Q (mL/jam)"; set ylabel "Galat model linear (%)"
set logscale y
plot "data/batas.dat" u 1:2 w l lc rgb "#d35400" t "Galat relatif", \
     1 w l dt 2 lc rgb "#c0392b" t "Ambang 1%"
unset logscale

set output "figures/pengosongan.png"
set xlabel "Waktu (jam)"; set ylabel "Debit Q (mL/jam)"; set key right top box; set yrange [80:104]
plot "data/waktu.dat" u 1:2 w l dt 2 lc rgb "#7570b3" t "Asumsi debit konstan", \
     "" u 1:3 w l lc rgb "#d35400" t "RK4 (tinggi cairan turun)"

set output "figures/variasi_jarum.png"
set yrange [*:*]; set logscale x; set logscale y; set format x "10^{%L}"
set xlabel "Hambatan klem R_k (Pa s/m^3)" noenhanced; set xlabel "Hambatan klem (Pa s/m^3)"
set ylabel "Debit Q (mL/jam)"; set key left bottom box
plot "data/jarum.dat" u 1:2 w l t "18G", "" u 1:3 w l t "20G", "" u 1:4 w l t "22G", "" u 1:5 w l t "24G"

unset logscale; set format x; set xrange [*:*]; set yrange [*:*]
set output "figures/validasi.png"
set xlabel "Waktu (jam)"; set ylabel "Debit Q (mL/jam)"; set key right top box
plot "data/validasi.dat" u 1:2 w l t "Python (RK4)", "" u 1:3 w p pt 6 t "MATLAB (ode45)"
