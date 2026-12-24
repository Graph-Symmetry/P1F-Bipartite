# Results for K(13,13)

One subfolder per search. Each search assumes one kind of symmetry and finds all classes that have it.

| folder | assumed symmetry | started by | classes |
|---|---|---|---|
| `subset1` | order 3 | `subset1_order3.bat` | 20,448 |
| `subset2` | cyclic group of order 4, keeps the two sides | `subset2_order4_cyclic.bat` | 1,182 |
| `subset3` | four-group (two commuting symmetries of order 2), keeps the two sides | `subset3_order4_fourgroup.bat` | 183 |
| `subset4` | group of order 4 in which some symmetries exchange the two sides | `subset4_order4_swap.bat` | 3,916 |
| `subset5` | order 13 | `subset5_order13.bat` | 9 |
| `estimate` | order 2, only a sample (made when you start `estimate.bat`) | `estimate.bat` | |

- `classes.txt`: the classes found by this search.
- `parts/`: working files of a run, not in the repository.

The subsets overlap: a class with several kinds of symmetry is in several of them. Together they give the 25,681
different classes in `classes/K13_13_P1F_aut_gt2.txt` in the main folder. There, `source 1+4` means that the class is in
`subset1` and `subset4`. In a `classes.txt` file the source is always 1 and has no meaning.
