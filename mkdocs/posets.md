# Posets

The rational functions take any finite Sage poset; the modular engine needs one whose Hasse diagram is a forest. This page covers the labelled tree posets $P_{m,\mathrm{idx}}$ used by the databases, some families of trees, the δ-chain condition, and the bounded P-partitions behind the computations.

## Tree posets and their labels

A tree poset is a poset whose Hasse diagram is a tree. The tree posets on $m$ elements are labelled $P_{m,0}, P_{m,1}, \dots$; this is the labelling used in the databases and the papers. It comes from Sage's canonical labelling, and for $m \le 13$ IdThick checks it against the published list and warns if the installed Sage labels differently.

Listing the tree posets on $m$ elements is done once per session and takes about 2 seconds for $m = 10$, 12 seconds for $m = 11$ and a minute for $m = 12$.

## tree_poset

The `tree_poset` returns $P_{m,\mathrm{idx}}$, the tree poset on `m` elements with label `index`, given arguments

- `m`: the number of elements
- `index`: the label, counting from 0, so at most one less than the number of tree posets on `m` elements

#### Example (A tree on four elements)

We construct $P_{4,5}$ and list its cover relations.

```python
sage: P = it.tree_poset(4, 5); P
Finite poset containing 4 elements
sage: P.cover_relations()
[[1, 3], [0, 3], [3, 2]]
```

So $P_{4,5}$ is the poset with $0 < 3$, $1 < 3$ and $3 < 2$.

## tree_posets

The `tree_posets` returns the list of all tree posets on `m` elements in label order, so that entry `idx` is $P_{m,\mathrm{idx}}$, given argument

- `m`: the number of elements

#### Example (Three and four elements)

We list the cover relations of the three tree posets on three elements, and count the tree posets on four elements.

```python
sage: [P.cover_relations() for P in it.tree_posets(3)]
[[[0, 1], [0, 2]], [[1, 2], [0, 2]], [[0, 2], [2, 1]]]
sage: len(it.tree_posets(4))
8
```

## tree_index

The `tree_index` returns the label `idx` such that `P` is isomorphic to $P_{m,\mathrm{idx}}$, where $m$ is the number of elements of `P`, given argument

- `P`: a tree poset

It raises `ValueError` if the Hasse diagram of `P` is not a tree. The first time it is used for a given $m$, it lists all tree posets on $m$ elements (see the timings above).

#### Example (Labels)

We recover the label of $P_{4,5}$, and find the labels of its dual and of the star poset on four elements.

```python
sage: P = it.tree_poset(4, 5)
sage: it.tree_index(P)
5
sage: it.tree_index(P.dual())
7
sage: it.tree_index(it.star_poset(4))
0
```

So the dual of $P_{4,5}$ is $P_{4,7}$, and the star poset on four elements is $P_{4,0}$.

## Families of trees

IdThick builds stars and complete trees on the elements $0, 1, \dots$, with the root $0$ at the bottom. Sage already has the others:

- `posets.ChainPoset(n)`: the path $0 < 1 < \dots < n-1$;
- `posets.UpDownPoset(n)`: the zigzag $0 < 1 > 2 < 3 \dots$;
- `P.dual()`: any of them upside down, for example a star with its centre on top.

## star_poset

The `star_poset` returns the star poset on `n` elements, in which $0$ is covered by each of $1, \dots, n-1$, given argument

- `n`: the number of elements

#### Example (Four elements)

We construct the star poset on four elements.

```python
sage: it.star_poset(4).cover_relations()
[[0, 1], [0, 2], [0, 3]]
```

## binary_tree_poset

The `binary_tree_poset` returns the complete binary tree of height $h$, with $2^{h+1} - 1$ elements, in which the root $0$ is at the bottom and $i$ is covered by $2i+1$ and $2i+2$, given argument

- `height`: the height $h$

#### Example (Height two)

We construct the complete binary tree of height $2$.

```python
sage: B = it.binary_tree_poset(2)
sage: len(B), B.cover_relations()
(7, [[0, 1], [0, 2], [1, 3], [1, 4], [2, 5], [2, 6]])
```

## kary_tree_poset

The `kary_tree_poset` returns the complete $k$-ary tree of the given height, in which the root $0$ is at the bottom and $i$ is covered by $ki + 1, \dots, ki + k$, given arguments

- `k`: the number of children of each inner element; for $k = 1$ the tree is the chain on `height + 1` elements
- `height`: the height

#### Example (Ternary tree)

We construct the complete ternary tree of height $1$.

```python
sage: it.kary_tree_poset(3, 1).cover_relations()
[[0, 1], [0, 2], [0, 3]]
```

This is the star poset on four elements.

## is_delta_chain

A finite poset $P$ satisfies Stanley's **δ-chain condition**, in the form used here, if for every $x \in P$ all maximal chains of the principal filter $\{y \geqslant x\}$ have the same length. For the local zeta functions this decides the functional equation: the condition implies it, and on all the data computed so far the converse holds too. The modular engine uses the symmetry that the functional equation gives only when the condition holds.

The `is_delta_chain` returns whether `P` satisfies the δ-chain condition, given argument

- `P`: a finite Sage poset

#### Example (Chains and trees)

We check the condition for a chain on three elements, for a tree on four elements, and for all eight tree posets on four elements.

```python
sage: it.is_delta_chain(Poset(([0, 1, 2], [[0, 1], [1, 2]])))
True
sage: it.is_delta_chain(Poset(([0, 1, 2, 3], [[0, 1], [1, 2], [0, 3]])))
False
sage: [it.is_delta_chain(Q) for Q in it.tree_posets(4)]
[True, False, True, True, True, True, True, True]
```

Among the tree posets on four elements, only $P_{4,1}$ fails the condition.

## bounded_P_partitions

For a finite poset $P$ and $n \geqslant 0$, the **bounded $P$-partitions** $L(P, n)$ are the tuples $v$ with entries in $\{0, \dots, n\}$, indexed like `list(P)`, with $v_x \geqslant v_y$ for every cover $x < y$ of $P$. $L(P, n)$ is the lattice the rational functions are computed over, and its elements name the variables of the fine `forest_P_Igusa`.

The `bounded_P_partitions` returns $L(P, n)$ as a sorted list, given arguments

- `P`: a finite Sage poset
- `n`: a non-negative integer

and keyword argument

- `lattice`: if `True`, include the all-zero and all-`n` tuples (the bottom and top of the lattice). Default: `False`.

#### Example (Chain)

We list the bounded $P$-partitions of the chain on two elements with entries at most $2$, first without and then with the bottom and top.

```python
sage: it.bounded_P_partitions(posets.ChainPoset(2), 2)
[(1, 0), (1, 1), (2, 0), (2, 1)]
sage: it.bounded_P_partitions(posets.ChainPoset(2), 2, lattice=True)
[(0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (2, 2)]
```

#### Example (Star poset)

We list the bounded $P$-partitions of the star poset on three elements with entries at most $1$.

```python
sage: it.bounded_P_partitions(it.star_poset(3), 1)
[(1, 0, 0), (1, 0, 1), (1, 1, 0)]
```
