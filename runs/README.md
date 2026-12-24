# Runs: one .bat file per case

Build the programs first: `build.bat` in the main folder. The runs also need Python 3, without extra packages.

| .bat file | prescribed symmetry | classes | time |
|---|---|---|---|
| `K13-13/subset1_order3.bat` | order 3 | 20,448 | about 28 hours |
| `K13-13/subset2_order4_cyclic.bat` | cyclic of order 4, keeps the sides | 1,182 | 9 minutes |
| `K13-13/subset3_order4_fourgroup.bat` | four-group, keeps the sides | 183 | 4 minutes |
| `K13-13/subset4_order4_swap.bat` | an involution that keeps the sides and a symmetry that exchanges them | 3,916 | 72 minutes (one thread) |
| `K13-13/subset5_order13.bat` | order 13 | 9 | half a minute |
| `K13-13/estimate.bat` | order 2: estimate of the number of classes | | 4 hours |
| `K11-11/subset1_order2.bat` | order 2, keeps the sides | 2,543 | 15 minutes |
| `K11-11/subset2_order4_swap.bat` | as for K(13,13) | 4 | seconds |
| `K11-11/subset3_order11.bat` | order 11 | 5 | seconds |
| `K11-11/estimate.bat` | order 2: test of the estimate | 2,531 are known | 2 minutes |

Times are for a laptop with an Intel Core i7-12700H processor and 8 threads. The cases overlap: a class can be found by
several of them, so the numbers for K(13,13) add up to more than 25,681.

- **Threads:** 6; set the variable `THR` for another number (at most 8). The programs run at low priority.
- **Stop and continue:** press Ctrl+C. When started again, a run continues after the last finished part.
- **Result:** a run compares its classes with the list in `../classes` and prints `OK` if the number is right and every
  class is in the list. The classes are saved in `result/subset<k>/classes.txt`; `result/README.md` describes the subsets.
- **Estimate:** start `estimate.bat` again to add more samples. The factorisations it finds are saved in `result/estimate/examples.txt`.

All `.bat` files call `run.py`, for example `python ..\run.py subset2 13` in the folder `K13-13`.
