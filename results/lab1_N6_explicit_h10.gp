# Run from the directory containing this script.
set encoding utf8
set terminal pngcairo size 1200,950 enhanced font 'Sans,12'
set output 'lab1_N6_explicit_h10.png'
set title 'N=6, lab1_N6_explicit_h10, t=100 s' noenhanced
set xlabel 'x, mm'
set ylabel 'y, mm'
set cblabel 'T, deg C'
set size ratio -1
set xrange [0:500]
set yrange [0:400]
set cbrange [0:100]
set palette defined (0 '#172b73', 0.25 '#157fbd', 0.5 '#42c6ac', 0.75 '#ffe375', 1 '#d92727')
set datafile missing 'NaN'
set pm3d map corners2color mean
set pm3d explicit
unset key
splot 'lab1_N6_explicit_h10_map.dat' using 1:2:3 with pm3d, 'outline.dat' using 1:2:(0) with lines lc rgb 'black' lw 1.5
