set terminal pngcairo size 800,700 enhanced font "Arial,13"
set output "03_tokamak_rz/tokamak_3d_exact.png"
set xlabel "X / R_0" offset 0,-1
set ylabel "Y / R_0" offset 0,-1
set zlabel "Z / R_0" rotate by 90
set grid xtics ytics ztics
set ticslevel 0
set view 60, 35
set key top right
splot "03_tokamak_rz/tokamak_rz_exact.dat" using 6:7:4 with lines lw 2.0 lc rgb "#1f78b4" title "Exact Integral Solution"
