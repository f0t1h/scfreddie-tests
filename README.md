# freddie-core-tests

Tests of [freddie-core](https://github.com/vpc-ccg/scFreddie). The freddie-core source tree is given as
`FREDDIE_CORE_DIR`; this repository builds it as a CMake subproject and links its `freddie` library.
freddie-core itself does not refer to this repository.

## Build and run

Requirements are those of freddie-core (GCC ≥ 14 or Clang ≥ 20, CMake ≥ 3.24, htslib and HiGHS).
CMake fetches doctest.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DFREDDIE_CORE_DIR=/path/to/freddie-core
cmake --build build -j
./build/freddie-tests
```

The freddie-core binary is built as well (`build/freddie-core/freddie-core`).

## Fixture

`tests/data/` holds a small fixture for `tests/test_fixture.cpp`: `fixture.bam` (207 simulated 10x alignments of
chromosome 21 that make three tints, with its index) and `fixture.celltypes.tsv` (the cell line of each read).
`tests/make_fixture.sh` cut it from the simulated data set and documents how.

## Layout

```
tests/ test_*.cpp (doctest)
tests/data/ fixture.bam, fixture.bam.bai, fixture.celltypes.tsv
tests/make_fixture.sh
```
