# IdThick

IdThick is a SageMath package for computing representation zeta functions of id-thick representations of forest quivers. 

A forest quiver is given as a finite poset $P$ whose Hasse diagram is a directed forest, and each rational function is computed for $P$ and a positive integer $n$.

IdThick computes four rational functions of $(P, n)$:

- the local zeta function,
- the topological zeta function,
- the forest P-Igusa function,
- the reduced zeta function,

each in a fine version and a coarse version; see the relevant documentation for definitions. Most of the work runs in a C kernel. The exact rational function is recovered from it with modular arithmetic, or computed directly over FLINT.

Users can choose to download and install a database of precomputed zeta functions for every tree poset with at most 13 elements.

## Install

IdThick needs SageMath and a C compiler (on macOS, the Xcode Command Line Tools). Install it into Sage's Python with

```
sage -pip install idthick
```

or, from a clone of the repository, `sage -pip install .` in its top folder. The other dependencies (`numpy`, `python-flint`, and `zstandard` on Python versions before 3.14) are installed automatically.

The C kernel is compiled the first time it is needed, which takes a few seconds; see [Performance and configuration](performance.md#the-c-kernel).

The databases are downloaded separately; see [Database](database.md#getting-a-database).

## Update

```
sage -pip install --upgrade idthick
```

## Uninstall

```
sage -pip uninstall idthick
```

Two folders outside the package are left behind. Delete them by hand if you like:

- `~/.cache/idthick`: the compiled C kernel (less than 1 MB in size);
- `~/.sage/idthick`: downloaded database(s).

## Importing

```python
sage: import idthick as it
```

Everything public is available from the top level, for example `it.local_zeta_function`.

### Example

```python
sage: import idthick as it
sage: P = it.tree_poset(2, 0)        # the chain 0 < 1
sage: it.local_zeta_function(P, 1)
1/(t^3 - t^2 - t + 1)
sage: it.topological_zeta_function(P, 1)
1/(2*s^2)
sage: it.forest_P_Igusa(P, 1)
1/(T^2 - 2*T + 1)
```

## What is in the documentation

- [Zeta functions](zeta-functions.md): the four functions and their options.
- [Posets](posets.md): the tree posets $P_{m,\mathrm{idx}}$, families of trees, and bounded P-partitions.
- [Database](database.md): downloading and opening a database, and every method for reading it.
- [Exploring the database](database-tutorial.md): looking through the data and testing a conjecture.
- [Database file format](database-format.md): the tables, for your own SQL queries.
- [Performance and configuration](performance.md): engines, threads, many computations at once, caches and environment variables.

## Citing

<!-- TODO: the paper (BibTeX) and the Zenodo DOI of the databases -->

If you use IdThick or its databases in your work, please cite the paper and the databases.
