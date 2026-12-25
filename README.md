# min-cost-max-flow

Minimum-cost maximum-flow - built entirely from scratch - finds,
among all ways to push the maximum possible amount of flow through
a capacitated, costed directed graph from a source to a sink, the
one whose total cost is smallest. It works by repeatedly finding
the cheapest remaining augmenting path and pushing as much flow
along it as that path's bottleneck capacity allows, until no more
augmenting path exists.

## Decisions worth knowing

- **Each added edge gets a reverse edge with negative cost and
  zero initial capacity, not a zero-cost residual edge**: a unit of
  flow sent back along the reverse edge represents canceling a unit
  that was going to cost `c`, so it must count as `-c`, or the
  algorithm would have no way to represent undoing a costed
  decision and could get stuck with a suboptimal routing.
- **The shortest path is found by cost using Bellman-Ford, not
  Dijkstra, on every augmentation**: reverse residual edges carry
  negative cost by construction, which plain Dijkstra cannot
  safely handle, while Bellman-Ford's relaxation approach makes no
  non-negativity assumption.
- **Always augmenting along the cheapest path guarantees the final
  flow is minimum-cost, not just some valid maximum flow**: this is
  the successive-shortest-paths theorem - the flow after every
  single augmentation is provably minimum-cost for the amount
  pushed so far, so the invariant still holds once the flow becomes
  maximum.

## Usage

```python
from min_cost_max_flow import MinCostMaxFlow

mcmf = MinCostMaxFlow(num_nodes)
mcmf.add_edge(u, v, capacity, cost)
max_flow, min_cost = mcmf.solve(source, sink)
```

## Tests

`pytest` (3 tests, including 60 random graphs) plus an end-to-end
demo: a two-warehouse, three-store shipping network routed through
a shared hub with per-route costs and capacities.

- `test_matches_an_independent_max_flow_value_and_respects_conservation`
  is the strongest available correctness check - the flow value is
  cross-checked against an independent, cost-blind Edmonds-Karp
  max-flow computation, and flow conservation plus capacity limits
  are re-derived directly from each edge's reported flow.

## Known limitations

- Bellman-Ford is run from scratch on every augmentation, giving
  O(V·E) per augmentation rather than the better amortized
  complexity a potential-based (Johnson's reweighting) version
  achieves - correct but not the fastest known approach.
- All capacities and costs are assumed to be non-negative integers
  on input (negative cost only ever appears internally, on reverse
  residual edges).
