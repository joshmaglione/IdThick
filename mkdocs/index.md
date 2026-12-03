# IdThick

IdThick is a SageMath package for computing representation zeta functions of id-thick representations of forest quivers. 

A forest quiver is given as a finite poset $P$ whose Hasse diagram is a directed forest, and each rational function is computed for $P$ and a positive integer $n$.

IdThick computes four rational functions of $(P, n)$:

- the local zeta function,
- the topological zeta function,
- the forest $P$-Igusa function,
- the reduced zeta function.

Most of the work runs in a C kernel. The exact rational function is recovered from it with modular arithmetic, or computed directly over FLINT.

Users can choose to download and install a database of precomputed zeta functions for every graphical tree poset with at most 13 elements.

## Install

IdThick needs SageMath and a C compiler (on macOS, the Xcode Command Line Tools). Install it into Sage's Python with

```bash
sage -pip install idthick
```

or, from a clone of the repository, `sage -pip install .` in its top folder. The other dependencies (`numpy`, `python-flint`, and `zstandard` on Python versions before 3.14) are installed automatically.

The C kernel is compiled the first time it is needed, which takes a few seconds; see [Performance and configuration](performance.md#the-c-kernel).

The database is downloaded separately; see [`download_database`](database.md#download_database).

## Update

```bash
sage -pip install --upgrade idthick
```

## Uninstall

```bash
sage -pip uninstall idthick
```

Two folders outside the package are left behind. Delete them by hand if you like:

- `~/.cache/idthick`: the compiled C kernel (less than 1 MB in size);
- `~/.sage/idthick`: the downloaded database.

## Importing

```python
import idthick as it
```

We will use the alias `it` throughout.


## Citing

If you use IdThick or its database in your work, please cite the paper and the database:

- Joshua Maglione, *IdThick Database*, version 1, Zenodo, 2026. [doi:10.5281/zenodo.24688155](https://doi.org/10.5281/zenodo.24688155)
