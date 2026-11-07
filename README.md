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

## Comparing with the Python implementation

`tests/py_split.py`, `tests/py_canon.py` and `tests/py_run.py` run the original Python implementation of freddie
and produce the same output as the corresponding `freddie-core split`, `canonize` and `run` commands with
`--legacy`. Set `FREDDIE_PY_SRC` to the directory containing the Python `freddie` package, and use a Python
environment with its dependencies:

```sh
export FREDDIE_PY_SRC=/path/to/freddie
python tests/py_split.py -b reads.bam --rname-to-celltypes cells.tsv -o py_split.jsonl
build/freddie-core/freddie-core split --legacy -b reads.bam --rname-to-celltypes cells.tsv -o cpp_split.jsonl
cmp py_split.jsonl cpp_split.jsonl
```

The Python ILP is slow on large tints. Pass the same `--max-reads N` to both `run` commands to skip tints with
more than N reads.

## Layout

```
tests/ test_*.cpp (doctest), py_*.py and oracle_common.py (Python comparison scripts)
```
