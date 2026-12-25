# All atomic Latin squares of order 13 with a symmetry

A Latin square is atomic when the three 1-factorisations given by its rows, its columns and its symbols are all perfect.
A symmetry is a renaming of rows, columns and symbols that gives the same square; it may also exchange these three roles.

**Result:** there are exactly 8 main classes of atomic Latin squares of order 13 with a symmetry other than the identity.
They are in `../classes/K13_atomic_latin_squares.txt`. An atomic square of order 13 outside this list has no symmetry.

## Why these searches are enough

A symmetry group with more than one element has an element of prime order p.

| case | the element | p | how it was done | squares found |
|---|---|---|---|---|
| A0 | keeps the roles | 3 or 13 | in the list of K(13,13) with \|Aut\| > 2 | 1-7 (all squares of that list) |
| A1 | keeps the roles | 2 | search `side` | 1, 2, 3, 4, 5 |
| A2 | exchanges two roles, fixes one row | 2 | search `swap` | 1, 3, 4, 5, 6, 7 |
| A3 | exchanges two roles, fixes all rows | 2 | perfect 1-factorisations of K(14), `k14.py` | 1, 3, 4, 5, 8 |
| A4 | rotates the three roles | 3 | search `rotate` | 1, 3, 6, 7 |

- Keeps the roles: only the primes 2, 3 and 13 are possible (`../METHOD.md`, lemmas 1 and 2).
- Exchanges two roles, say columns and symbols: the symbols can be renamed so that the element is (r, x, y) -> (r', y, x),
  and row r' is the inverse of row r. The cell with L(r, x) = x is mapped to a cell with the same x and the same symbol,
  so r' = r. Hence the 13 cells of this kind are all in fixed rows. If only one row is fixed, it is the identity (A2). If
  two rows are fixed, they are reflections that generate a dihedral group with a 13-cycle, so each has one such cell, and
  all 13 rows are fixed. Then the square is a perfect 1-factorisation of K(14) without one point (A3). There are 23 of
  them (J. H. Dinitz and D. K. Garnick).
- Rotates the roles: after renaming, L(x, y) = z implies L(y, z) = x (A4).

## Files

- `atomic.cpp`: the search. The comments at the top explain the cases. `build.bat` builds `atomic.exe`.
- `K11_test.bat`: order 11, some seconds. 7 main classes are known; the searches find 4 (`side`), 5 (`swap`) and
  2 (`rotate`) of them. `atomic.exe known`, `check_pairs.py` and `check_rot.py` compute from the known squares which of
  them have these symmetries: the same ones.
- `K13_side.bat` (13 hours, 8 threads), `K13_swap.bat` (17 minutes, 6 threads), `K13_rotate.bat` (2.2 hours, 8 threads):
  order 13. They run at low priority. Ctrl+C stops; when started again they continue with the parts not finished. `set
  THR=4` before the start gives 4 threads.
- `K14_remove_vertex.bat`: case A3, some seconds. `K14_P1F.txt`: the 23 perfect 1-factorisations of K(14).
- `diagonals.py`: the starting points of `rotate`. `run.py`: runs the parts of a search.
- `K13-13/side`, `swap`, `rotate`, `k14`: the results. `classes.txt`: the squares found; `log.txt`: one line for each
  part, with its number of nodes.
