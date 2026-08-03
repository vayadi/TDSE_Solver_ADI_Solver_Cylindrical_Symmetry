gcc -Wall -O3 -std=c99 -I/opt/usr -c parameters.c
gcc -Wall -O3 -std=c99 -I/opt/usr -c io.c
gcc -Wall -O3 -std=c99 -I/opt/usr -c ics.c
gcc -Wall -O3 -std=c99 -I/opt/usr -c -fopenmp evolution.c
gcc -Wall -O3 -std=c99 -I/opt/usr -c 2d-split-step-cylindrical.c
#gcc -Wall -O3  -L/opt/usr/lib  -o 2d-split-step-FFT 2d-split-step-FFT.o parameters.o io.o ics.o evolution.o -lfftw3_threads -lfftw3 -lm -lpthread 
#
gcc -Wall -O3 -fopenmp -I/opt/usr -L/opt/usr/lib/  -o 2d-split-step-cylindrical 2d-split-step-cylindrical.o parameters.o io.o ics.o evolution.o  -lfftw3 -lfftw3_omp -lm 


