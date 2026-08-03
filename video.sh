

ffmpeg -r 5 -i test-%03d.png test2.avi


#convert -delay 10 1dschgraph-*.png movie.mpg
#convert -set delay 11 -colorspace RGB -colors 32 -dispose 1 -loop 0  1dschgraph-*.png 1dschgraph-right.gif
#convert -set delay 3 -colorspace GRAY -colors 16 -dispose 1 -loop 0 -scale 50% *.png Output.gif
#ffmpeg -f image2 -framerate 25 -start_number 0 -r 3 -i 1dschgraph-%d.png  test.avi

