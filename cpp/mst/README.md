# Minimum spanning forests

The public entry points are in [MinimumSpanningTree.hpp](../../include/mst/MinimumSpanningTree.hpp).
Each algorithm's `run()` lives in a source file named after its class.
[MinimumSpanningTree.cpp](MinimumSpanningTree.cpp) contains the shared graph operations,
component labeling and Hagerup verification. The exact algorithms call `run_exact`, which
passes the solver an edge list with dense endpoints and a separate list of original vertex
IDs. It uses the latter to restore the endpoints of selected edges.
[The MST tests](../../test/testMinimumSpanningTree.cpp)
exercise the public algorithms and verify the resulting forests with `check()`.

## Contraction and verification

[MinimumSpanningTree.cpp](MinimumSpanningTree.cpp) assigns a dense, immutable ID to each
nonloop input edge. The ID breaks weight ties throughout construction. Each contraction
updates a vertex count and an edge vector. Only the vertices are renumbered, so every
selected ID still indexes the original input. Reading the input and writing the result
cost O(U + m) time and space, where U is the upper node ID bound. No arrays depend on
the input's edge ID bound.

* In a Borůvka round, a strict cheapest choice at each active vertex rules out cycles of
  length greater than two in the directed choices. Scanning the edges once commits a mutual
  choice once. Component labeling, contraction and parallel-edge bucketing take linear work
  in the current minor. `BoruvkaMinimumSpanningTree::step` appends original edge IDs
  and contracts the minor in place for one round. [`iterate`](BoruvkaMinimumSpanningTree.cpp)
  stops at the requested number of rounds or when no edges remain. KKT requests two rounds
  and Chazelle requests c rounds per component. Standalone Borůvka and Chazelle's base case
  omit the round limit to run to completion.
  [Kruskal](KruskalMinimumSpanningTree.cpp) uses NetworKit union-find.
  [Prim](PrimMinimumSpanningTree.cpp) maintains a queue of incident edges and drops entries
  whose endpoints have both been reached.
* In Hagerup's verifier, King's reduction uses the same `BoruvkaMinimumSpanningTree::step`.
  Before contraction it records the parent of each vertex and **both** upward labels
  of a mutual choice. Contracting a tree preserves simplicity and the final isolated
  vertex becomes the root. The sizes of successive trees decrease geometrically. In the shared
  [OptimalLCA](../../include/structures/lca/OptimalLCA.hpp), half-logarithmic blocks for
  an Euler tour of length L cost O(sqrt(L) log² L) for all shapes and O(L) for the sparse
  table over block minima. Each query splits at its LCA in constant time.
  `solve_tree` numbers parents after their children. A forward pass therefore propagates
  the depth masks bottom-up, removing each parent's depth as in Hagerup §3. The subsequent
  traversal answers the queries on the full branching tree. The depth masks fit in a word,
  the median table has at most twice as many entries as leaves, and Komlós's bound on the
  binary searches gives linear total work. Deleting the smallest and largest set bits
  preserves the upper median. This gives one table lookup per mask during preprocessing.
  Forest queries are grouped once. Verification checks membership and spanning separately
  and compares **raw** weights for optimality.
* [Karger–Klein–Tarjan](KargerKleinTarjanMinimumSpanningTree.cpp) implements §3 of the
  1995 paper in `sample_msf`. The two rounds leave at most n/4 vertices per child.
  An independent fair coin per edge gives at most m/2 expected left edges.
  The provisional forest from the left child is used only by `remove_heavy_edges`.
  It retains disconnected pairs and compacts the light edges in place before the right call.
  Lemma 2.1 gives at most twice the contracted vertex count in expected right edges.
  Summing along left paths as in Theorem 4.2 gives O(n + m) expected work and hence also
  bounds expected peak storage. Exactness holds for every sequence of sample choices.

## Deterministic construction

[Chazelle (2000)](Chazelle2000MinimumSpanningTree.cpp) implements §§2–5 using RAM indices for
records and the saturated schedule, with comparisons alone on weights. Each `run()`
builds the table S and allocates the edge marks once for all recursive calls to `msf`.
The original paper also gives a pointer-machine implementation. Here c = 16, so
8/c = 1/2 and the initial rounds reduce the vertex count by at least 2^16 whenever
a hierarchy is needed.

* `build_hierarchy` exposes a missing parent at retraction. The paper gives a target for
  height one and above and describes the increasing path on p. 1038. To reconcile these,
  a new leaf stays visible through the next fusion decision. If no fusion applies, the
  leaf retracts before its parent can extend. The border minimum is then recomputed.
  With just two remaining singleton frames, the last cut is a parallel bundle. Its
  cheapest working link resolves that cut directly, as in the final fusion of the example.
  Other unfinished frames are sealed from the deepest upward.
* `seal` assigns a new local vertex on retraction and reuses the bridge endpoint on fusion.
  Crossing links point to the original border records. Their working prices freeze on
  admission, and the earlier endpoint stays in its frame until all later frames are sealed.
  Moving a list of links preserves its minimum. Each original vertex changes owner O(d) times.
  Only border edges can become bad (§1.2), so `seal` can emit each local graph C_z minus B
  directly. A fusion contributes its designated bridge to F only when that bridge is good.
* `collapse` follows the order on pp. 1035–1037. `mark_bad_border` snapshots corrupted
  source entries before `destroy_and_cluster` drains the specified columns. The pending
  extension participates in this snapshot and retains its saved price. `route_winners`
  distinguishes the two reinsertion cases using each outside vertex's stack of paired
  witnesses. A collapse removes a suffix of the stack and at most one paired group survives
  among the merged frames. Its witness follows its owner through `meld_survivors` and
  `seal`. Routing costs constant time per item plus O(d²) per path operation.
* The shared [SoftHeap](../../include/structures/heap/SoftHeap.hpp) implements the interface
  of §1.3. Handles keep their original keys and share a current price per batch. A batch
  moves by list splicing. At rank k, each full transfer accounts for at least s(k) items
  crossing that rank once. A partial batch can also leave a depleted node or a former root
  once per node. The bounds on batch capacities and root repairs are given next to `fill`
  and `repair`. Meld scans through the smaller maximum rank plus carries. The sum of maximum
  ranks plus a constant times the number of roots pays for these scans since a link removes
  a root and increases maximum rank by at most one. A first raise queues one notification.
  Marking consumes each notification once. Drain visits the tree once, including lazy
  deletions, charged to the insertions. On deletion `retire` may raise an already bad,
  nonselected handle to the largest key. This preserves price monotonicity and the corrupt
  count without traversing the batch. [Heap tests](../../test/testHeap.cpp) check prices,
  rates, equal keys, arbitrary deletion, destructive melds and first-raise notifications.
* Lemmas 4.1–4.2 give at most 4m₀ inserts and m₀/2 + d³n₀ bad edges. Heap operations
  and bookkeeping thus cost O(m₀ + d²n₀). In step 4, the local calls use t−1 and
  append their forests to `retained`, which already contains B and the good bridges.
  Step 5 restricts G₀ to these IDs (F ∪ B) and recurses with t, restoring the original
  endpoints even for discarded bad edges. Lemma 3.1 permits dropping every other edge. The local
  edge counts sum to at most m₀ minus the bad count and expansions sum to at most dn₀.
  This yields the §5 bound O(t(m + d³(n−1))) including recursive allocations.
  At the top level this gives O(m α(m,n)) on connected input and also bounds peak
  temporary storage. The hierarchy tests start with 2¹⁸ vertices whose cheapest edges
  pair up in each of the 16 initial rounds. The four remaining vertices exercise a
  cycle and a fusion into an existing parent vertex after a retraction.

## Weight estimation

The [weight estimator](ChazelleRubinfeldTrevisanMinimumSpanningTree.cpp) implements the
integer case of Chazelle, Rubinfeld and Trevisan (2005), Figs. 1–2. It borrows the graph.
Sparse node IDs require an O(U) pass for uniform sampling. On unsorted lists,
each rejected incidence becomes a private loop as in the supplied design. Virtual
degrees sum to twice the virtual edge count in each component. Queue positions identify
reverse incidences even for parallel edges. A trial completing exactly at its budget
uses no extra coin, as required by the expectation calculation on pp. 1372–1373.

In `run(w, eps)`, the estimator draws 3 ceil(4w/ε) samples for one common degree cutoff.
This rounds the audit's ln(16) factor up to 3, keeping failure probability below 1/16.
Otherwise the bias in the sum is at most εn/2. With r ≥ 64/ε² fresh independent roots per
threshold, Theorem 6 bounds the probability of fluctuation above εM/3 by
9/(2rε²), where M is the optimum and 2w < n. Together these give success probability
above 3/4. Each doubling halves survival probability. With average degree d, the expected
cutoff is O(dw/ε), giving O(dw ε⁻² log(dw/ε)) expected work. A trial stores only discovered
vertices.

When wr ≥ n, the expected O(dn) work of exact KKT fits this budget. This extends the
large-weight case in §3.2 and avoids overflowing sample counters at tiny tolerances.
The branch test uses r > ⌊(n−1)/w⌋. For w ≥ 2, any r ≥ 2⁶³ selects KKT.
`sample_count` computes the ceiling in two 32-bit parts so each part fits exactly
even with binary64 `long double`. The square of a binary32 tolerance is exact at
that precision. If division rounds to an integer, a fused multiply-add reveals
which side of that integer the true quotient lies on.

The exact branch accumulates integer weights in `long double`. Each addition must
recover the edge weight when the previous sum is subtracted. This subtraction is
exact once the previous sum is at least the edge weight. Smaller sums fit exactly
because the weights have at most 32 bits. The unit-weight shortcut checks the
significant bits of n−1 directly. Any rounding here raises `std::range_error`, even
if the requested tolerance is loose. `checked_weight` separately checks the final
conversion to `edgeweight` against ε using a fused multiply-add.

In the sampling branch wr < n ≤ 2⁶⁴ and w ≥ 2 imply ε > 2⁻²⁹ and n > 512. The bias and
fluctuation bounds above leave over εM/8 for rounding. Both sums have nonnegative terms.
Pairwise summation preserves the draw order and limits each term to at most 63 additions
within a threshold and 32 across thresholds. Including the ratios, scaling and final
conversion, fewer than 110 roundings affect any term. At binary64 precision or better
with round-to-nearest, the relative error is below 2⁻⁴⁵, well within this margin.
