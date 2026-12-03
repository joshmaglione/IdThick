# IdThick

A SageMath package for computing representation zeta functions of id-thick representations of forest quivers.

Given a finite poset P whose Hasse diagram is a forest and a positive integer n, IdThick computes the following:

- the local zeta function;
- the topological zeta function;
- the forest P-Igusa function;
- the reduced zeta function.

Most of the work runs in a C kernel. Exact results are recovered by modular arithmetic or computed directly over FLINT. A separate database, [published on Zenodo](https://doi.org/10.5281/zenodo.24688155), holds precomputed coarse local and topological zeta functions for every tree quiver with at most 13 vertices.

**Documentation:** https://joshmaglione.com/IdThick/

## Install

IdThick needs SageMath and a C compiler.

```bash
sage -pip install idthick
```

Or run `sage -pip install .` in a clone of this repository. The C kernel is compiled the first time it is needed.

## Example

```python
sage: import idthick as it
sage: P = it.star_poset(3)
sage: it.topological_zeta_function(P, 2)
(4*s - 1)/(36*s^7 - 84*s^6 + 69*s^5 - 24*s^4 + 3*s^3)
```