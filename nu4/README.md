# Latin squares of order 13 with exactly four row-Hamiltonian conjugates (ν = 4)

A Latin square gives three 1-factorisations of K(n,n): by its rows, its columns and its symbols. ν is twice the number of
these that are perfect, so it is 0, 2, 4 or 6 (Allsop and Wanless, https://arxiv.org/abs/2211.13826). Squares with ν = 6 are
atomic, see `../atomic`. We call squares with **ν = 4** quadruple-conjugate Hamiltonian: two of the three are perfect, the
third is not.

A symmetry is a renaming of rows, columns and symbols that gives the same square; it may also exchange these three roles. An
autotopism is a symmetry that keeps the roles. The numbers below count the identity.

**Result:** there are exactly 4 main classes of Latin squares of order 13 with ν = 4 and more than two symmetries. These are
also exactly the ones with an autotopism other than the identity. They are in `../classes/K13_nu4_latin_squares.txt`.

| square | autotopisms | all symmetries | in `../classes/K13_13_P1F_aut_gt2.txt` |
|---|---|---|---|
| Q13.1 | 52 | 52 | #5, #6 |
| Q13.2 | 39 | 78 | #7 |
| Q13.3 | 39 | 78 | #8 |
| Q13.4 | 6 | 12 | #116 |

**Not covered:** squares with ν = 4 and exactly two symmetries, the identity and one that exchanges the two perfect roles. For
order 11 there are 8 main classes of this kind. For order 13 we do not know if they exist.

## Why this is complete

An autotopism of prime order p is an automorphism of the two perfect 1-factorisations, so p is 2, 3 or 13 (`../METHOD.md`).
- p = 3 or 13: both 1-factorisations have more than two automorphisms, so they are in the list of K(13,13) with |Aut| > 2.
  That list has 5 classes with ν = 4, which are the 4 main classes above.
- p = 2: the search in this folder. It finds 7 main classes: Q13.1, Q13.4 and the 5 atomic squares that have an autotopism of
  order 2 (squares 1 to 5 of `../classes/K13_atomic_latin_squares.txt`).

A symmetry cannot move the role that is not perfect. So the autotopisms are all symmetries or half of them, and a square with
more than two symmetries has an autotopism other than the identity.

## Table of symmetries

`K13_symmetries.bat` counts the main classes of order 13 with ν ≥ 2 by their symmetries. It contains all 25,677 main classes with
more than two symmetries, and the atomic square 8, which has two.

| ν | autotopisms | all symmetries | main classes |
|---|---|---|---|
| 2 | 2 | 4 | 3,881 |
| 2 | 3 | 3 | 20,250 |
| 2 | 3 | 6 | 66 |
| 2 | 4 | 4 | 1,348 |
| 2 | 6 | 6 | 87 |
| 2 | 6 | 12 | 23 |
| 2 | 12 | 12 | 3 |
| 2 | 12 | 24 | 6 |
| 2 | 26 | 26 | 1 |
| 2 | 26 | 52 | 1 |
| 4 | 6 | 12 | 1 |
| 4 | 39 | 78 | 2 |
| 4 | 52 | 52 | 1 |
| 6 | 1 | 2 | 1 |
| 6 | 3 | 18 | 2 |
| 6 | 12 | 24 | 2 |
| 6 | 12 | 72 | 1 |
| 6 | 78 | 156 | 1 |
| 6 | 2028 | 12168 | 1 |

The 25,677 main classes with more than two symmetries are 25,666 with ν = 2, 4 with ν = 4 and 7 with ν = 6. They give the
25,681 perfect 1-factorisations with |Aut| > 2: 4 of the main classes (Q13.1 and the atomic squares 2, 4 and 5) generate two
non-isomorphic 1-factorisations of the bipartite graph K(13,13), and the others generate one.

## The search

Rows 0, 1 and 2 are the start; row 2 is the image of row 1 under the autotopism. Row 1 must be the smallest one over all rows and
columns, which leaves 3,290 starts. For each start the program lists all possible rows 3, 5, 7, 9 and 11, each with its image, and
takes one from every list. Two rows fit if they differ by a 13-cycle. The columns are tested as soon as two row pairs are taken.

## Files

- `build.bat`: builds `nu4.exe` and `symtable.exe`. Needs Visual Studio (MSVC) and a processor with AVX2.
- `K11_test.bat`: order 11, some seconds. Finds 7 main classes, 3 with ν = 4 and 4 atomic, and prints the table for order 11.
- `K13.bat`: order 13, 15 hours with 8 threads. Ctrl+C stops it; started again it continues. `set THR=4` before the start
  gives 4 threads.
- `K13_symmetries.bat`: the table above, about a minute.
- `nu4.cpp`: the search. `run.py`: runs its parts. `symtable.cpp`: the table of symmetries.
- `K13-13/classes.txt`: the 7 main classes found. `K13-13/log.txt`: one line for each of the 658 parts.
- `K11_exchange_squares.txt`: 18 main classes of order 11 with ν ≥ 4 and a symmetry that exchanges two perfect roles, from another
  search of ours. It is only used for the table of order 11.

## Tests

- Order 11: the table for the 2,660 main classes with a symmetry is equal, line by line, to the one of Allsop and Wanless
  (Australas. J. Combin. 95 (2026), 114-130).
- Order 11: the search finds all main classes with ν ≥ 4 that have an autotopism of order 2, and a plain backtrack
  (`nu4 search 11 out.txt`) finds the same 9 solutions.
- Order 13: the search finds all 7 squares that were known before and have an autotopism of order 2, and no others.
