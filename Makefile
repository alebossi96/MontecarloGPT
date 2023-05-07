CC = g++
CFLAGS = -Wall -Wextra -pedantic -Ofast #-g

main: main.o montecarlo.o
	$(CC) main.o montecarlo.o -o main $(shell pkg-config --libs opencv4)

main.o: main.cpp montecarlo.cpp Makefile montecarlo.hpp
	$(CC) -c $(CFLAGS) main.cpp montecarlo.cpp $(shell pkg-config --cflags opencv4)

clean:
	rm *.o main *.so
