# Perfect 1-factorisations of the complete bipartite graph K(13,13)

A 1-factorisation of K(n,n) is **perfect** when the union of any two of its factors is one cycle of length 2n. This
repository holds the complete list, up to isomorphism, of the perfect 1-factorisations of K(13,13) with more than two
automorphisms: **25,681 classes**. It also holds the programs, the proof that the list is complete, and an estimate for
the classes with exactly two automorphisms.

| \|Aut\| | 3 | 4 | 6 | 12 | 24 | 26 | 39 | 52 | 78 | 156 | 4056 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| classes | 20,250 | 5,229 | 156 | 28 | 9 | 1 | 2 | 3 | 1 | 1 | 1 |

**|Aut| = 2:** about 17 million classes (standard error 5 million), estimated by sampling. This counts the classes whose
symmetry keeps the two sides of the graph. 34 examples are included.

**Atomic Latin squares of order 13 with a symmetry (also of order 2):** exactly 8 main classes. This is a complete search, not
an estimate; see `atomic/README.md`.

**Latin squares of order 13 with exactly four row-Hamiltonian conjugates (ν = 4):** exactly 4 main classes have more than two
symmetries; see `nu4/README.md`.

The K(13,13) lists and 8 atomic Latin squares of order 13 are also on Zenodo:
https://doi.org/10.5281/zenodo.25612834

## Contents

- `classes/` — the lists.
  - `K13_13_P1F_aut_gt2.txt`: all 25,681 classes with |Aut| > 2.
  - `K13_13_P1F_aut2_examples.txt`: 34 examples with |Aut| = 2.
  - `K11_11_P1F_aut_gt1.txt`: the 2,657 classes of K(11,11) with |Aut| > 1, used to test the programs. They are from our
    full enumeration of K(11,11), which has 687,121 classes, the number published by J. Allsop and I. M. Wanless
    (Australas. J. Combin. 95 (2026), 114-130).
  - `K13_atomic_latin_squares.txt`: the 8 main classes of atomic Latin squares of order 13 that have a symmetry.
  - `K13_nu4_latin_squares.txt`: the 4 main classes of Latin squares of order 13 with ν = 4 and more than two symmetries.
- `atomic/` — the search that shows that these 8 are all; see `atomic/README.md`.
- `atomic15/` — there is no atomic Latin square of order 15 with 4 or more symmetries; see `atomic15/README.md`.
- `nu4/` — the search for the squares with ν = 4, and a table of the symmetries of all squares; see `nu4/README.md`.
- `METHOD.md` — the method, and the proof that the five searches together give every class with |Aut| > 2.
- `src/` — `p1f_bip.cpp` (the search) and `cyclic_p1f.cpp` (order 13). C++17, MSVC. Build with `build.bat`.
- `runs/` — one `.bat` file per search; see `runs/README.md`. The classes found by each search are in
  `runs/K13-13/result` and `runs/K11-11/result`.
- `analysis/verify.bat` — checks the lists with a separate Python program that shares nothing with the search.

## File format

Each class has a header, then one line per factor: a list of edges `u v u v ...` on the 2n vertices. The two sides are
the even and the odd vertices.

```
#1 |Aut| = 4056 (side-inv 169, swap-inv 26, source 1+2+4+5)
```

- `side-inv`, `swap-inv`: the number of automorphisms of order 2 that keep and that exchange the two sides.
- `source`: the searches that found the class (K(13,13), |Aut| > 2 only): 1 = `subset1` to
  5 = `subset5`, described in `runs/K13-13/result/README.md`.

## How the list was checked

- Order 3: 164 of the 1,104 parts were also run with an older version of the program, without the two symmetries that
  save time. All 9,561 classes it found are in the final result.
- Order 4 (`subset2` and `subset3`) was searched with two independent programs: the same 1,365 classes.
- K(11,11), order 2: the program finds exactly the 2,543 known classes. The estimate gives the known number as well.
- `analysis/verify.bat` checks every class in the lists.

## Help

Read `runs/README.md` for the searches. For a question or a problem, open an issue:
https://github.com/Graph-Symmetry/P1F-Bipartite/issues. Please give the `.bat` file you started and the text it printed.

## Licence

Source code: MIT. The lists in `classes/`: CC0 1.0. See `LICENSE`. To cite, see `CITATION.cff`.
