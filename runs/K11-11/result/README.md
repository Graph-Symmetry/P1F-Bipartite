# Results for K(11,11), the test of the programs

One subfolder per search. Each search assumes one kind of symmetry and finds all classes that have it.

| folder | assumed symmetry | started by | classes |
|---|---|---|---|
| `subset1` | order 2, keeps the two sides | `subset1_order2.bat` | 2,543 |
| `subset2` | group of order 4 in which some symmetries exchange the two sides | `subset2_order4_swap.bat` | 4 |
| `subset3` | order 11 | `subset3_order11.bat` | 5 |
| `estimate` | order 2, only a sample (made when you start `estimate.bat`) | `estimate.bat` | |

- `classes.txt`: the classes found by this search. The source in the headers is always 1 and has no meaning.
- `parts/`: working files of a run, not in the repository.

The subsets overlap. The known classes are in `classes/K11_11_P1F_aut_gt1.txt` in the main folder.
