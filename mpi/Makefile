CC = mpicc
CFLAGS = -O2 -Wall -Wextra

.PHONY: all clean

all: life3d-mpi

life3d-mpi: life3d-mpi.c
	$(CC) $(CFLAGS) -o life3d-mpi life3d-mpi.c

clean:
	rm -f life3d-mpi