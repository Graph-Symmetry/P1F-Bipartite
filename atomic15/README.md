# Atomic Latin squares of order 15 with 4 or more symmetries: none

A Latin square is atomic when the three 1-factorisations given by its rows, its columns and its symbols are all perfect.
A symmetry is a renaming of rows, columns and symbols that gives the same square; it may also exchange these three roles.
No atomic Latin square of order 15 is known; 15 is the smallest open order. I. M. Wanless suggested this search.

**Result (computer search, December 2026):** there is no atomic Latin square of order 15 with 4 or more symmetries (the identity is counted).
It is still not known whether any atomic Latin square of order 15 exists. If one exists, it has only 1, 2 or 3 symmetries.

Below, L is an atomic Latin square of order 15 and G is its group of symmetries. A is the subgroup that keeps the three roles.

## 1. Symmetries of prime order that keep the roles

Let t be such a symmetry, of prime order p. If t fixes lines in two of the roles, the fixed lines form a subsquare, with the same number f
of lines in each role. An atomic square has no subsquares of order 2 to 14, so f = 1. Otherwise t has fixed lines in at most one role.

- p = 13, 11: impossible, 15 = 13 + 2 = 11 + 4 gives 2 or 4 fixed lines in each role.
- p = 7: one fixed line in each role. Search: none.
- p = 5: no fixed lines in two roles, 0, 5, 10 or 15 in the third. Search: none.
- p = 3: no fixed lines in two roles, a multiple of 3 in the third. Search for 6, 9, 12 and 15: none. 0 and 3 are open (section 5).
- p = 2: one fixed line in each role.

| p | fixed rows | program | nodes | squares |
|---|---|---|---|---|
| 7 | 1 | `atomg` | 104,091,629 | 0 |
| 7 | 1 | `atgrp` (second program) | 24,932,639 | 0 |
| 5 | 5, 10 | `atomg` | 17,261 each | 0 |
| 5 | 5, 10, 15 | `atgrp` | 267,276, 13, 4 | 0 |
| 5 | 0 | `atomt` | 24,271,339,917 | 0 |
| 3 | 6, 9, 12, 15 | `atgrp` | see section 5 | 0 |

So |G| = 2^a 3^b. If |G| >= 5, then G has a subgroup of order 4, 6 or 9. From here on G is this subgroup.

## 2. Exchange of two roles, order 2

After renaming it is (r, c, s) -> (c, r, k(s)). A cell (c, c) holds a symbol fixed by k. The cells of a fixed symbol form a symmetric
permutation, so at least one of them is on the diagonal. For two fixed symbols the product of the two permutations is a 15-cycle, so each
has exactly one diagonal cell. Hence k fixes 1 or all 15 symbols. If it fixes all, L is symmetric, and there is no symmetric atomic Latin
square of order 15 (Gill and Wanless, arXiv:1905.07535). So k fixes exactly one symbol.

## 3. Order 4 is impossible

- G = A: an element of order 2 fixes one row. In a cyclic group the 14 other rows would be in cycles of length 4. In Z2 x Z2 each of the
  three involutions fixes exactly one row, so the orbits have length 1 or 4, with at most one of length 1; 15 is not of this form.
- G is not A: A has an involution t, and x in G exchanges two roles, say rows and columns. If G is cyclic, x^2 = t fixes exactly one
  symbol, so the other 14 symbols are in cycles of x of length 4. If G = Z2 x Z2, then x, t and xt each fix exactly one symbol, the same
  one because they commute, and the other 14 symbols are in orbits of length 4. Both are impossible.

## 4. Orders 6 and 9: 32 cases

The case is given by A, by the permutation of the roles, and by the orbits on rows, columns and symbols.

- 6A, G = A. Z6 is impossible: the only column fixed by the involution would be fixed by the element of order 3, and the same for symbols.
  S3: orbits 3 + 6 + 6 on columns and on symbols, 6 types on the rows.
- 6B, |A| = 3, exchange of two roles: 3 types for Z6 and 6 types for S3 on the symbols.
- 6C, |A| = 2, rotation of the roles: Z6, one case.
- 6D, |A| = 1: S3 acting on the three roles, one case.
- 9E, G = A. Z9 is impossible: its subgroup of order 3 would have fixed lines in every role. Z3 x Z3: no orbit of length 1, and 2 or 5
  orbits of length 3 in each role; a subgroup of order 3 has fixed lines in at most one role. This gives 13 types.
- 9F, |A| = 3, rotation of the roles: one case for Z9 and one for Z3 x Z3.

Search `atgrp`, all 32 cases: 13,422,362,132 nodes, no square (`results/order6_9.txt`).

## 5. What is left: orders 3 and 2

**Order 3, roles kept, 6 or more fixed rows: searched completely, no square** (`K15_order3_fixed.bat`, less than a minute):

| fixed rows | nodes | squares |
|---|---|---|
| 6 | 246,487 | 0 |
| 9 | 5,240 | 0 |
| 12 | 7 | 0 |
| 15 | 6 | 0 |

**The other cases are open.** Estimates by random probes in the search tree (`atgrp ... est`); a core of a laptop processor makes about 1.0e13 nodes in a year.

| symmetry | nodes | core-years |
|---|---|---|
| order 3, keeps the roles, 0 fixed rows | about 1e15 (large variance) | about 100 |
| order 3, keeps the roles, 3 fixed rows | about 3.1e15 | about 300 |
| order 3, rotates the three roles | about 2.4e17 | about 24,000 |
| order 2, keeps the roles | about 5e23 | about 5e10 |
| order 2, exchanges two roles | about 8e28 | about 8e15 |

`sample.py` searched random parts of each of these five cases for 8 minutes and found no square (`results/sample_order3_2.txt`). That is a
very small part of each tree and proves nothing.

## 6. Tests

- `test_K13.py` (`results/test_K13.txt`): 69 subgroups of order 6, 9, 12 and 18 of the groups of the 8 atomic squares of order 13 in
  `../classes/K13_atomic_latin_squares.txt`. Every complete search found the square itself, and no class outside the list. For orders 9, 12
  and 18 the search without the use of the centraliser gave the same classes.
- `atomg`, order 11, p = 5: the 6 known main classes with such a symmetry. `atomt`, orders 11 and 13, p = 11 and 13: 2 classes each.
- `atomt` against a simple program, all Latin squares of order 9 with a symmetry of order 3 without fixed lines: the same 111 classes.
- The case list in sections 1 to 4 was made by hand. Nobody else has checked it yet.

## Files

- `build.bat`: builds the four programs. Windows, Visual Studio, a processor with AVX2; Python 3 (`numpy` is not needed).
- `K15_order3_fixed.bat` (less than a minute), `K15_order7_and_5_fixed.bat` (minutes), `K15_order5.bat` (4.8 hours, 8 threads), `K15_groups_6_9.bat` (1.8 hours, 8 threads). Low
  priority. Ctrl+C stops; started again they continue with the parts not finished. `set THR=4` before the start gives 4 threads.
- `atomg.cpp`, `atomt.cpp`: one symmetry of prime order that keeps the roles. `atgrp.cpp`: any group, given by generators in a file.
- `cases15.py`: writes the 32 cases to `grp/`. `cases_prime.py`: cases of prime order for `atgrp`, in `grp_prime/`.
- `sample.py`: random parts of the open cases. `grplib.py`: group functions. `canon.cpp`: canonical form of an atomic square. `run.py`, `run_grp.py`: run the parts of a search.
- `results/`: nodes and number of squares of the searches.
