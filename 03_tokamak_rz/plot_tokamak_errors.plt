set terminal pngcairo size 800,500 enhanced font "Arial,13"
set output "03_tokamak_rz/tokamak_conservation_errors.png"

set xlabel "Gyrophase {/Symbol F} [rad]"
set ylabel "Absolute Conservation Error"
set logscale y
set format y "10^{%L}"
set yrange [1e-17:1e-12]
set grid
set key top right

plot "03_tokamak_rz/tokamak_rz_exact.dat" using 1:(abs($8) + 1e-17) with lines lw 2.0 lc rgb "#1f78b4" title "|{/Symbol D}E_{kin} / E_0| (Kinetic Energy)", \
     "03_tokamak_rz/tokamak_rz_exact.dat" using 1:(abs($9) + 1e-17) with lines lw 2.0 dt 2 lc rgb "#d95f02" title "|{/Symbol D}H| (Canonical Z-Momentum)"
