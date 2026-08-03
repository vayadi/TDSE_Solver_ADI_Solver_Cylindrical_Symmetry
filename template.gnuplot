# template.gnuplot
#set term png
set terminal pngcairo size 1024,720
set output "OUTFILE"
set title "2d-Schrodinger"
#set style data dots
#set style data linespoints
#set zrange [200.0:800.0]
set zrange [0.:0.45]
#set yrange [-0.001:0.05]
#plot "DATAFILE" using 1, "wpotential.dat" using 1
#plot "DATAFILE" using 1
#plot "DATAFILE" using 2
splot "DATAFILE"
