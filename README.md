# Erdős #426 — exact maximum number of unique subgraphs, n ≤ 8; lower bounds n = 9, 10

**Finite partial result only.** Erdős problem #426 (prize $25 for a disproof,
$100 for a proof) asked whether some graph on n vertices has
≫ 2^(n choose 2)/n! distinct unique subgraphs. It was answered **no** by
Bradač and Christoph, *Unique subgraphs are rare* (arXiv:2410.16233, 2024):
the normalised maximum tends to 0. Nothing here reproves or improves that,
and nothing here is prize-eligible. This package computes the exact finite
values of the unnormalised maximum for n ≤ 8 and explicit lower bounds for
n = 9, 10.

## Definitions

A subgraph of G is a vertex subset S together with a subset of the edges of
G inside S (not necessarily induced). A type H (isomorphism class of graphs
on at most n vertices) is *unique* in G if exactly one subgraph of G is
isomorphic to H. f(n) is the maximum, over all graphs G on n vertices, of
the number of unique types in G. **The empty graph (0 vertices) is counted**,
following the "subset of vertices" definition of Bradač–Christoph; it is
always unique, so subtract 1 from every value below under the convention
that excludes it.

## Results

| n | f(n) | extremal graphs (up to iso) | extremal edges | graph6 of one extremal graph |
|---|------|------------------------------|----------------|------------------------------|
| 1 | 2 | 1 | 0 | `@` |
| 2 | 3 | 1 | 1 | `A_` |
| 3 | 4 | 1 | 1 | `B_` |
| 4 | 7 | 1 | 4 | `C{` |
| 5 | 11 | 1 | 5 | `Dj_` |
| 6 | 34 | 1 | 10 | `E\|n?` |
| 7 | 133 | 1 | 12 | `F\]u?` |
| 8 | 1164 | 1 | 18 | `Gpv}v?` |

Second-best values: f(7) runner-up 131, f(8) runner-up 1150; the census
prints the runner-up for every n. Normalised by 2^(n choose 2)/n!, the values n = 6, 7, 8 are
0.747, 0.320, 0.175, consistent with the Bradač–Christoph limit 0.

Lower bounds (explicit graphs, not claimed optimal):

- **f(9) ≥ 20254**, attained by the 23-edge graph `H~iIgv^`
  (mask 66429506463), whose exact unique-type count is 20254
  (by number of vertices r = 0..9: 1, 0, 0, 0, 0, 0, 0, 9, 469, 19775).
- **f(10) ≥ 54117**, from the 25-edge graph `ICfnU\zs?`
  (mask 6132967534972): 54116 singleton classes of the isomorphism
  invariant "sorted multiset of (degree, triangle-count) pairs" among its
  spanning copies — a singleton invariant class is a unique type — plus 1
  for the empty graph. The true unique count of this graph is larger.

Masks: bit t is edge (i, j), i < j, edges in lexicographic order.
Machine-readable values are in `results.json`.

## Method

`census.c` builds, for each k ≤ 8, a table mapping every labelled graph on
k vertices to its isomorphism-type id, by marking orbits under all k!
permutations (type counts 1, 1, 2, 4, 11, 34, 156, 1044, 12346 for
k = 0..8, matching OEIS A000088). It then evaluates every isomorphism type
G on n ≤ 8 vertices: all copies (S, edge subset) are enumerated (Gray code
over edge subsets) and counted by type id via the tables; types with count
exactly 1 are unique. For n = 8 this is 12346 graphs and 3,486,659,648
copies in total.

Independent checks:

- `verify2.c` + `canon2.h`: a second implementation using canonical forms
  (colour refinement + individualisation branching, minimum leaf encoding)
  instead of orbit tables. It reproduces the unique count 1164 of the
  n = 8 extremal graph and the exact count 20254 of the n = 9 graph.
  Canonical-form invariance was tested under random relabellings and the
  type counts for n ≤ 7 reproduced (1, 2, 4, 11, 34, 156, 1044).
- `verify.py`: a third, Python implementation reproducing f(n) and the
  extremal masks for n ≤ 6, graph6 decoding for every stated graph, and
  negative controls (empty host: exactly 2 unique types; complete host:
  exactly 3, for 2 ≤ n ≤ 6).
- `invariant.c`: recomputes the n = 10 invariant-class count 54116.

## Novelty check (2026-12-28, before computing and again before publishing)

OEIS term searches for 2,3,4,7,11,34 and for 2,3,4,7,11,34,133,1164 and
34,133,1164 returned no results (no sequence, hence no b-file/Links to
check); Zenodo API searches for "Erdos 426" and "unique subgraphs" + Erdos
returned 0 records; DataCite API returned one irrelevant thesis; the Erdős
Problem a Day board lists #426 as DISPROVED (Bradač–Christoph) with no
submission on finite values located; teorth/erdosproblems has no issue on
unique subgraphs of #426. This is a negative search, not a priority claim:
small values may exist in sources not located.

## Reproduce

    sh run.sh

Compiles with cc -O3 and runs the census (n ≤ 8, ~1 minute, ~0.6 GB RAM
for the k = 8 type table), the Python checks, the canonical-form checks
(n = 8 extremal graph and n = 9 graph, ~1 minute) and the n = 10 invariant
count (~30 s). Expected final line: `ALL CHECKS PASS`.

## Provenance and disclosure

Signed: David Balsa <davidbp87@gmail.com>. Consent: yes — David authorised
this work and its publication. The mathematics and code were produced by
Muse (Meta) Spark 1.3 with adversarial-review subagents; David did not
personally check the mathematics. This is not human peer reviewed.
