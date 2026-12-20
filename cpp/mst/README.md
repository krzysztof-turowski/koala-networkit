# Minimum spanning forests

The public entry points are in [MinimumSpanningTree.hpp](../../include/mst/MinimumSpanningTree.hpp).
The notes below identify the paper procedures and the representation choices used in this module.
The tests in [testMinimumSpanningTree.cpp](../../test/testMinimumSpanningTree.cpp) also exercise
the private phase boundaries.

## Contraction and verification

[MinimumSpanningTree.cpp](MinimumSpanningTree.cpp) assigns a dense, immutable ID to each
nonloop input edge. The ID breaks weight ties throughout construction. Each minor renumbers
only its vertices. Reading the input and writing the result cost O(U + m) time and space,
where U is the upper node ID bound. No arrays depend on the input's edge ID bound.

* In a Borůvka round, a strict cheapest choice at each active vertex rules out cycles of
  length greater than two in the directed choices. Scanning the edges once commits a mutual
  choice once. Component labeling, contraction and parallel-edge bucketing take linear work
  in the current minor. Kruskal uses NetworKit union-find. Prim maintains a queue of incident
  edges and drops entries whose endpoints have both been reached.
* In [Hagerup.cpp](Hagerup.cpp), King's reduction keeps **both** upward labels of a mutual
  choice. The sizes of successive contracted trees decrease geometrically. For Euler tour
  length L, half-logarithmic blocks cost O(sqrt(L) log² L) for all shapes and O(L) for
  the sparse table over block minima. Each query splits at its LCA in constant time.
  Hagerup §§3–4 apply to each resulting full branching tree. The depth masks fit in a word,
  the median table has at most twice as many entries as leaves, and Komlós's bound on the
  binary searches gives linear total work. Forest queries are grouped once. Verification
  checks membership and spanning separately and compares **raw** weights for optimality.
* Karger–Klein–Tarjan (1995), §3, is implemented by `sample_msf`. The two rounds leave at
  most n/4 vertices per child. Independent fair sampling gives at most m/2 expected left
  edges. Lemma 2.1 gives at most twice the contracted vertex count in expected right edges.
  Summing along left paths as in Theorem 4.2 gives O(n + m) expected work and hence also
  bounds expected peak storage. Exactness holds for every sequence of sample choices.

## Deterministic construction

[Chazelle.cpp](Chazelle.cpp) implements Chazelle (2000), §§2–5. It uses RAM indices for
records and the saturated schedule, with comparisons alone on weights. The original paper
also gives a pointer-machine implementation. Here c = 16, so 8/c = 1/2 and the initial
rounds reduce the vertex count by at least 2^16 whenever a hierarchy is needed.

* `MstActivePath` exposes a missing parent at retraction. A new vertex starts a height-one
  frame or retracts as a leaf into the existing height-one frame. `seal` assigns a new
  local vertex on retraction and reuses the bridge endpoint on fusion. Moving a list of
  crossing links preserves its minimum. Each original vertex changes owner O(d) times.
  The incident edges share that owner record, avoiding a scan of all edges on every move.
* `move_border` snapshots corrupted source entries, drains the specified columns, clusters,
  routes and melds. Each outside vertex keeps a stack of paired witnesses. The paired
  group in a frame shares a predecessor by INV2. A collapse removes a suffix of the stack
  and at most one paired group survives among the merged frames. Its witness follows its
  owner. Thus routing costs constant time per item plus O(d²) per path operation.
* [BorderHeap.hpp](detail/BorderHeap.hpp) realizes the fixed-rate interface in §1.3.
  A batch moves as a list in constant time. At rank k, each full transfer accounts for
  at least s(k) items crossing that rank once. A partial batch can also leave a depleted
  node or a former root once per node. The bounds on batch capacities and root repairs
  are given next to `fill` and `repair`. Meld scans through the smaller maximum rank
  plus carries. The sum of maximum ranks plus a constant times the number of roots
  pays for these scans since a link removes a root and increases maximum rank by at most
  one. Marking consumes each notification once. A nonselected, already bad handle can
  be raised to the largest key at deletion without increasing the corrupt count.
* Lemmas 4.1–4.2 give at most 4m₀ inserts and m₀/2 + d³n₀ bad edges. Heap operations
  and bookkeeping thus cost O(m₀ + d²n₀). In `refine`, the local forests use t−1
  and exclude all bad IDs. The final recursion uses t and restores those IDs with
  their original endpoints. Lemma 3.1 permits dropping every other edge. The local
  edge counts sum to at most m₀ minus the bad count and expansions sum to at most dn₀.
  This yields the §5 bound O(t(m + d³(n−1))) including recursive allocations.
  At the top level this gives O(m α(m,n)) on connected input and also bounds peak
  temporary storage. The hierarchy test starts after the initial contractions to
  exercise fusions and the restoration of indispensable bad edges on small inputs.

## Weight estimation

[ChazelleRubinfeldTrevisan.cpp](ChazelleRubinfeldTrevisan.cpp) implements the integer
case of Chazelle, Rubinfeld and Trevisan (2005), Figs. 1–2. The estimator borrows the
graph. Sparse node IDs require an O(U) pass for uniform sampling. On unsorted lists,
each rejected incidence becomes a private loop as in the supplied design. Virtual
degrees sum to twice the virtual edge count in each component. Queue positions identify
reverse incidences even for parallel edges. A trial completing exactly at its budget
uses no extra coin, as required by the expectation calculation on pp. 1372–1373.

For independent draws and adequate arithmetic precision, the common cutoff fails with
probability at most 1/16. Otherwise the bias in the sum is at most εn/2. With r ≥ 64/ε²
roots per threshold, Theorem 6 bounds the probability of fluctuation above εM/3 by
9/(2rε²), where M is the optimum and 2w < n. Together these give success probability
above 3/4. Each doubling halves survival probability. With average degree d, the expected
cutoff is O(dw/ε), giving O(dw ε⁻² log(dw/ε)) expected work. A trial stores only discovered
vertices. The large-range branch uses KKT, whose expected linear cost fits this bound.
