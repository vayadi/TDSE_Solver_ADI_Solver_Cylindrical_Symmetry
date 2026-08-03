# Plotting.sh
#!/bin/bash
tmpfile=./temp.$$
touch $tmpfile
x=1
while [ $x -le 9 ]
do
  sed '
        s/DATAFILE/test-'${x}'.dat/
        s/DATAFILE/test-'${x}'.dat/
        s/OUTFILE/test-00'${x}'.png/' template.gnuplot  > $tmpfile
  gnuplot $tmpfile
  x=$((x + 1))
done

while [ $x -le 99 ]
do
  sed '
        s/DATAFILE/test-'${x}'.dat/
        s/DATAFILE/test-'${x}'.dat/
        s/OUTFILE/test-0'${x}'.png/' template.gnuplot  > $tmpfile
  gnuplot $tmpfile
  x=$((x + 1))
done

#while [ $x -le 499 ]
#do
#  sed '
#        s/DATAFILE/test-'${x}'.dat/
#        s/DATAFILE/test-'${x}'.dat/
#        s/OUTFILE/test-'${x}'.png/' template.gnuplot  > $tmpfile
#  gnuplot $tmpfile
#  x=$((x + 1))
#done


rm ./temp.$$
