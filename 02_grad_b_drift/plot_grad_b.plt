set terminal pngcairo size 800,600 enhanced font "Arial,14"
set output "02_grad_b_drift/grad_b_drift_exact.png"
set xlabel "Modulus parameter m"
set ylabel "Normalized Drift Velocity V_D / V_0"
set xrange [0:5]
set yrange [-1:0.8]
set grid
set key right bottom
set arrow from 0,0 to 5,0 nohead dt 3 lc rgb "black"
set arrow from 1.210406,-1 to 1.210406,0 nohead dt 2 lc rgb "black"
set label "m = 1.2104..." at 1.35, -0.85
plot "02_grad_b_drift/grad_b_drift_curve.dat" using 1:2 with lines lw 2.5 lc rgb "#d95f02" title "Exact (Elliptic Integrals)", \
     "02_grad_b_drift/grad_b_drift_curve.dat" using 1:3 with lines lw 2.0 lc rgb "#1f78b4" title "Drift Approx. (-m/8)"
