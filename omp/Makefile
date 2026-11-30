CC = gcc
CFLAGS = -O2 -fopenmp -Wall -Wextra

.PHONY: all clean

all: life3d-omp

life3d-omp: life3d-omp.c
	$(CC) $(CFLAGS) -o life3d-omp life3d-omp.c

clean:
	rm -f life3d-omp