# Runs: one .bat file per case

Build the programs first: `build.bat` in the main folder. The runs also need Python 3, without extra packages.

| .bat file | prescribed symmetry | classes | time |
|---|---|---|---|
| `K13-13/order3.bat` | order 3 | 20,448 | about 28 hours |
| `K13-13/order4.bat` | cyclic of order 4, keeps the sides | 1,182 | 9 minutes |
| `K13-13/four.bat` | four-group, keeps the sides | 183 | 4 minutes |
| `K13-13/swap.bat` | an involution that keeps the sides and a symmetry that exchanges them | 3,916 | 72 minutes (one thread) |
| `K13-13/cyclic.bat` | order 13 | 9 | half a minute |
| `K13-13/estimate.bat` | order 2: estimate of the number of classes | | 4 hours |
| `K11-11/order2.bat` | order 2, keeps the sides | 2,543 | 15 minutes |
| `K11-11/swap.bat` | as for K(13,13) | 4 | seconds |
| `K11-11/cyclic.bat` | order 11 | 5 | seconds |
| `K11-11/estimate.bat` | order 2: test of the estimate | 2,531 are known | 2 minutes |

Times are for a laptop with an Intel Core i7-12700H processor and 8 threads. The cases overlap: a class can be found by
several of them, so the numbers for K(13,13) add up to more than 25,681.

- **Threads:** 6; set the variable `THR` for another number (at most 8). The programs run at low priority.
- **Stop and continue:** press Ctrl+C. When started again, a run continues after the last finished part.
- **Result:** a run compares its classes with the list in `../classes` and prints `OK` if the number is right and every
  class is in the list. Its files are in the subfolder `work_K<n>_<case>`; `result.txt` holds the classes.
- **Estimate:** start `estimate.bat` again to add more samples. The factorisations it finds are saved in `examples.txt`.

All `.bat` files call `run.py`, for example `python run.py order4 13`.
