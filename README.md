# Parallel and Distributed Computing Project

## Game of Life 3D

### Description

The life game is a zero-player game, that starts from an initial distribution of individuals in the game space. The game evolves by computing new generations of individuals based on simple rules.

### Rules

The simulation runs on a 3D toroidal cube (`N x N x N`, 26 Moore neighbors per cell) with 9 living species (`1` to `9`, and `0` for dead cells):

- a live cell with 4 or fewer live neighbors dies;
- a live cell with 5 to 13 live neighbors lives on to the next generation;
- a live cell with more than 13 live neighbors dies;
- a dead cell with 7 to 10 live neighbors becomes a live cell of the most common neighboring species (ties are broken in favor of the smallest species ID).

## Purpose of this project

The purpose of this project is to gain experience in parallel programming on shared and distributed memory systems, using OpenMP and MPI.

## Solutions and Status

| Variant | Directory | Status |
| --- | --- | --- |
| Serial | [`serial/`](./serial/) | Implemented (`life3d.c`, `Makefile`) |
| OpenMP | [`omp/`](./omp/) | Pending (`Makefile` only; `life3d-omp.c` not yet committed) |
| MPI | [`mpi/`](./mpi/) | Pending (`Makefile` only; `life3d-mpi.c` not yet committed) |

## Build and Run

### Serial version

Build on Linux (with GCC and OpenMP):

```bash
make -C serial
```

On systems without OpenMP (for example, macOS with Apple Clang or minimal toolchains), build using the C11 wall-clock fallback:

```bash
make -C serial CFLAGS="-O2 -Wall -Wextra"
```

Run with:

```bash
./serial/life3d <generations> <cells> <density> <seed>
```

Arguments:

- `generations`: number of generations to simulate (integer `>= 0`; generation `0` is the initial grid)
- `cells`: cube side length `N` (integer `> 0`)
- `density`: initial population density (float in `[0, 1]`)
- `seed`: integer seed for the PRNG

Output format:

- `stdout`: one line per species (`1` to `9`) in the format `<species> <max_count> <generation>`, reporting the maximum population reached by each species and the first generation where it occurred.
- `stderr`: wall-clock execution time in seconds (`%.1fs`).

Example:

```bash
./serial/life3d 10 16 0.4 42
```

Expected `stdout`:

```text
1 387 8
2 451 9
3 319 1
4 293 1
5 263 1
6 347 1
7 254 1
8 233 1
9 217 1
```

Clean build artifacts:

```bash
make -C serial clean
```

### OpenMP and MPI versions (once implemented)

Once `omp/life3d-omp.c` and `mpi/life3d-mpi.c` are added:

```bash
# OpenMP
make -C omp
OMP_NUM_THREADS=4 ./omp/life3d-omp 10 16 0.4 42

# MPI (requires an MPI toolchain such as OpenMPI or MPICH)
make -C mpi
mpirun -np 4 ./mpi/life3d-mpi 10 16 0.4 42
```

## Comparing Variants

All variants use the same deterministic initial grid generator and rules, so for any fixed `<generations> <cells> <density> <seed>` they must produce identical `stdout` while `stderr` reports wall-clock time.

To verify correctness and compare timings reproducibly:

```bash
ARGS="100 64 0.4 42"

./serial/life3d $ARGS > serial.out 2> serial.time
OMP_NUM_THREADS=4 ./omp/life3d-omp $ARGS > omp.out 2> omp.time
mpirun -np 4 ./mpi/life3d-mpi $ARGS > mpi.out 2> mpi.time

diff -u serial.out omp.out
diff -u serial.out mpi.out

echo "serial: $(cat serial.time)"
echo "omp:    $(cat omp.time)"
echo "mpi:    $(cat mpi.time)"
```
