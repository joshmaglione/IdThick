# Posets

The rational functions take any finite Sage poset; the modular engine needs one whose Hasse diagram is a forest. This page covers the labelled tree posets $P_{m,\mathrm{idx}}$ used by the databases, some families of trees, the δ-chain condition, and the bounded P-partitions behind the computations.

## Tree posets and their labels

A tree poset is a poset whose Hasse diagram is a tree. The tree posets on $m$ elements are labelled $P_{m,0}, P_{m,1}, \dots$; this is the labelling used in the databases and the papers. It comes from Sage's canonical labelling, and for $m \le 13$ IdThick checks it against the published list and warns if the installed Sage labels differently.

Listing the tree posets on $m$ elements is done once per session and takes about 2 seconds for $m = 10$, 12 seconds for $m = 11$ and a minute for $m = 12$.

## tree_poset

Returns $P_{m,\mathrm{idx}}$, the tree poset on `m` elements with label `index` (counting from 0).

- `m`: the number of elements.
- `index`: the label, from 0 to one less than the number of tree posets on `m` elements.

### Example

```python
sage: import idthick as it
sage: P = it.tree_poset(4, 5); P
Finite poset containing 4 elements
sage: P.cover_relations()
[[1, 3], [0, 3], [3, 2]]
```

## tree_posets

Returns the list of all tree posets on `m` elements, in label order: entry `idx` is $P_{m,\mathrm{idx}}$.

- `m`: the number of elements.

### Example

```python
sage: import idthick as it
sage: [P.cover_relations() for P in it.tree_posets(3)]
[[[0, 1], [0, 2]], [[1, 2], [0, 2]], [[0, 2], [2, 1]]]
sage: len(it.tree_posets(4))
8
```

## tree_index

Returns the label of a tree poset: the `idx` with $P$ isomorphic to $P_{m,\mathrm{idx}}$, where $m$ is the size of $P$. Raises `ValueError` if the Hasse diagram of `P` is not a tree.

- `P`: a tree poset.

This lists all tree posets on $m$ elements the first time it is used for a given $m$ (see the timings above).

### Example

```python
sage: import idthick as it
sage: P = it.tree_poset(4, 5)
sage: it.tree_index(P)
5
sage: it.tree_index(P.dual())
7
sage: it.tree_index(it.star_poset(4))
0
```

## Families of trees

IdThick builds stars and complete trees on the elements $0, 1, \dots$, with the root $0$ at the bottom. Sage already has the others:

- `posets.ChainPoset(n)`: the path $0 < 1 < \dots < n-1$;
- `posets.UpDownPoset(n)`: the zigzag $0 < 1 > 2 < 3 \dots$;
- `P.dual()`: any of them upside down, for example a star with its centre on top.

## star_poset

Returns the star on `n` elements: $0$ is covered by each of $1, \dots, n-1$.

- `n`: the number of elements.

### Example

```python
sage: import idthick as it
sage: it.star_poset(4).cover_relations()
[[0, 1], [0, 2], [0, 3]]
```

## binary_tree_poset

Returns the complete binary tree of the given height, with $2^{h+1} - 1$ elements: the root $0$ is at the bottom and $i$ is covered by $2i+1$ and $2i+2$.

- `height`: the height $h$.

### Example

```python
sage: import idthick as it
sage: B = it.binary_tree_poset(2)
sage: len(B), B.cover_relations()
(7, [[0, 1], [0, 2], [1, 3], [1, 4], [2, 5], [2, 6]])
```

## kary_tree_poset

Returns the complete $k$-ary tree of the given height: the root $0$ is at the bottom and $i$ is covered by $ki + 1, \dots, ki + k$. For $k = 1$ this is the chain on `height + 1` elements.

- `k`: the number of children of each inner element.
- `height`: the height.

### Example

```python
sage: import idthick as it
sage: it.kary_tree_poset(3, 1).cover_relations()
[[0, 1], [0, 2], [0, 3]]
```

## is_delta_chain

Returns whether `P` satisfies Stanley's δ-chain condition, in the form used here: for every $x \in P$, all maximal chains of the principal filter $\{y \geqslant x\}$ have the same length.

- `P`: a finite Sage poset.

For the local zeta functions this decides the functional equation: the condition implies it, and on all the data computed so far the converse holds too. The modular engine uses the symmetry that the functional equation gives only when this returns true.

### Example

```python
sage: import idthick as it
sage: it.is_delta_chain(Poset(([0, 1, 2], [[0, 1], [1, 2]])))
True
sage: it.is_delta_chain(Poset(([0, 1, 2, 3], [[0, 1], [1, 2], [0, 3]])))
False
sage: [it.is_delta_chain(Q) for Q in it.tree_posets(4)]
[True, False, True, True, True, True, True, True]
```

## bounded_P_partitions

Returns the bounded P-partitions $L(P, n)$ of `P`: the tuples $v$ with entries in $\{0, \dots, n\}$, indexed like `list(P)`, with $v_x \geqslant v_y$ for every cover $x < y$ of `P`. They are returned as a sorted list. $L(P, n)$ is the lattice the rational functions are computed over, and its elements name the variables of the fine `forest_P_Igusa`.

- `P`: a finite Sage poset.
- `n`: a non-negative integer.
- `lattice`: if true, include the all-zero and all-`n` tuples (the bottom and top of the lattice). Default: `False`.

### Example

```python
sage: import idthick as it
sage: it.bounded_P_partitions(posets.ChainPoset(2), 2)
[(1, 0), (1, 1), (2, 0), (2, 1)]
sage: it.bounded_P_partitions(posets.ChainPoset(2), 2, lattice=True)
[(0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (2, 2)]
sage: it.bounded_P_partitions(it.star_poset(3), 1)
[(1, 0, 0), (1, 0, 1), (1, 1, 0)]
```
