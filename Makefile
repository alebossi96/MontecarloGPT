CC = g++
CFLAGS = -Wall -Wextra -pedantic -Ofast #-g

main: main.o montecarlo.o
	$(CC) main.o montecarlo.o -o main $(shell pkg-config --libs opencv4)

main.o: main.cpp montecarlo.cpp Makefile montecarlo.hpp
	$(CC) -c $(CFLAGS) main.cpp montecarlo.cpp $(shell pkg-config --cflags opencv4)
python: montecarlo.cpp  montecarlomodule.cpp Makefile montecarlo.hpp
	$(CC) -c `python3.10-config --cflags --ldflags` -I/usr/include/numpy/ -fopenmp -Ofast -Wall -fpic -pedantic -lm montecarlo.cpp montecarlomodule.cpp $(shell pkg-config --cflags opencv4)
	$(CC) -shared -lm  -fopenmp -o montecarlomodule.so montecarlo.o montecarlomodule.o $(shell pkg-config --libs opencv4)
clean:
	rm *.o main *.so
