# Posets

The rational functions take a finite graphical forest poset: a Sage poset whose Hasse diagram is a forest. This page covers the labelled graphical tree posets $P_{m,\mathrm{idx}}$ used by the database, some families of trees, the $\delta$-chain condition, and the bounded $P$-partitions behind the computations. 



## bounded_P_partitions

For a finite poset $P$ and a positive integer $n$, the **bounded $P$-partitions** $L(P, n)$ are the non-zero tuples $v$ with entries in $\{0, \dots, n\}$, indexed like `list(P)`, with $v_x \geqslant v_y$ for every cover $x < y$ of $P$.

The `bounded_P_partitions` returns $L(P, n)$ as a sorted list, given arguments

- `P`: a finite Sage poset
- `n`: a positive integer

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

## is_delta_chain

A finite poset $P$ satisfies Stanley's **$\delta$-chain condition**, in the form used here, if for every $x \in P$ all maximal chains of the principal filter $\{y \geqslant x\}$ have the same length.

The `is_delta_chain` returns whether $P$ satisfies the $\delta$-chain condition, given argument

- `P`: a finite Sage poset

#### Example (Chains and trees)

We check the condition for a chain on three elements, for a tree on four elements, and for all eight graphical tree posets on four elements.

```python
sage: it.is_delta_chain(Poset(([0, 1, 2], [[0, 1], [1, 2]])))
True
sage: it.is_delta_chain(Poset(([0, 1, 2, 3], [[0, 1], [1, 2], [0, 3]])))
False
sage: [it.is_delta_chain(Q) for Q in it.tree_posets(4)]
[True, False, True, True, True, True, True, True]
```

Among the graphical tree posets on four elements, only $P_{4,1}$ fails the condition.




# Graphical tree posets and their labels

A **graphical tree** (resp. **forest**) **poset** is a poset whose Hasse diagram is a tree (resp. forest). The graphical tree posets on $m$ elements are labelled $P_{m,0}, P_{m,1}, \dots$; this is Sage's canonical labelling and is used in the database.


## tree_index

The `tree_index` returns the label `idx` such that $P$ is isomorphic to $P_{m,\mathrm{idx}}$, where $m$ is the number of elements of $P$, given argument

- `P`: a graphical tree poset

The first time it is used for a given $m$, it lists all graphical tree posets on $m$ elements. For posets in the database, [`Database.index`](database.md#index) finds the label without doing this.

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

So the dual of $P_{4,5}$ is $P_{4,7}$, and the star poset on four elements is $P_{4,0}$. (One could see this [here](https://joshmaglione.com/IdThickApp/#m=4&a=0-2,1-2,2-3&n=2&k=local) as well.)


## tree_poset

The `tree_poset` returns $P_{m,\mathrm{idx}}$, the graphical tree poset on `m` elements with label `index`, given arguments

- `m`: the number of elements
- `index`: the label, counting from 0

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

The `tree_posets` returns the list of all graphical tree posets on `m` elements in label order, so that entry `idx` is $P_{m,\mathrm{idx}}$, given argument

- `m`: the number of elements

#### Example (Three and four elements)

We list the cover relations of the three graphical tree posets on three elements, and count the graphical tree posets on four elements.

```python
sage: [P.cover_relations() for P in it.tree_posets(3)]
[[[0, 1], [0, 2]], [[1, 2], [0, 2]], [[0, 2], [2, 1]]]
sage: len(it.tree_posets(4))
8
```



# Families of trees

IdThick builds stars and complete trees on the elements $0, 1, \dots$, with the root $0$ at the bottom. Sage already has other common families or constructions:

- `posets.ChainPoset(n)`: the path $0 < 1 < \dots < n-1$;
- `posets.UpDownPoset(n)`: the zigzag $0 < 1 > 2 < 3 \dots$;
- `P.dual()`: any of them upside down, for example a star with its centre on top.


## binary_tree_poset

The complete binary tree of height $h$ is the rank-$h$ poset with $2^{h+1} - 1$ elements where the root $0$ is at the bottom and $i$ is covered by $2i+1$ and $2i+2$. The `binary_tree_poset` returns the complete binary tree of height $h$, given argument

- `height`: the height $h$

#### Example (Height two)

We construct the complete binary tree of height $2$.

```python
sage: B = it.binary_tree_poset(2)
sage: len(B), B.cover_relations()
(7, [[0, 1], [0, 2], [1, 3], [1, 4], [2, 5], [2, 6]])
```

## kary_tree_poset

The complete $k$-ary tree of height $h$ is the rank-$h$ poset where the root $0$ is at the bottom and $i$ is covered by $ki + 1, \dots, ki + k$. The `kary_tree_poset` returns the complete $k$-ary tree given arguments

- `k`: the number of children of each inner element; for $k = 1$ the tree is the chain on `height + 1` elements
- `height`: the height

#### Example (Ternary tree)

We construct the complete ternary tree of height $1$.

```python
sage: it.kary_tree_poset(3, 1).cover_relations()
[[0, 1], [0, 2], [0, 3]]
```

This is the star poset on four elements.


## star_poset

The star poset on $n$ elements $\{0,1,\dots, n-1\}$ is the poset where $0$ is covered by each of $1, \dots, n-1$, and distinct positive $i$ and $j$ are incomparable.
The `star_poset` returns the star poset on $n$ elements, given argument

- `n`: the number of elements

#### Example (Four elements)

We construct the star poset on four elements.

```python
sage: it.star_poset(4).cover_relations()
[[0, 1], [0, 2], [0, 3]]
```
