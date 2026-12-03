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

## Fixture tests

Two tests require a small fixture that is not included: a sorted, indexed `fixture.bam` and its
`fixture.celltypes.tsv`, placed in `tests/data/` or in the directory given by `-DFREDDIE_TEST_DATA_DIR`. Without
the fixture, these tests are skipped.

## Layout

```
tests/ test_*.cpp (doctest)
```
