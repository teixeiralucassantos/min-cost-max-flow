"""Minimum-cost maximum-flow - built from scratch - finds, among
all ways to push the maximum possible amount of flow through a
capacitated, costed directed graph from a source to a sink, the one
whose total cost (capacity actually used, times that edge's
per-unit cost, summed over every edge) is smallest. It works by
repeatedly finding the cheapest remaining way to push one more unit
of flow (an augmenting path of minimum cost) and pushing as much
flow along it as that path's bottleneck capacity allows, until no
more augmenting path exists.

## Why each added edge gets a reverse edge with negative cost and
zero initial capacity, not just a residual edge with zero cost

Pushing flow along an edge must be cheaply undoable if a cheaper
overall routing later turns out to need to reduce what was pushed
there - that's what the residual graph construction is for
generally. But for a *cost-aware* residual graph, the reverse edge
must carry the *negative* of the forward edge's cost, not zero: a
unit of flow sent back along the reverse edge represents canceling
a unit that was going to cost `c`, so it must count as a `-c`
adjustment to the running total, or the algorithm would have no way
to represent "undoing a costed decision" and could get trapped
reproducing a suboptimal routing it could otherwise have corrected.

## Why the shortest path by cost (not by hop count or capacity)
must be found on every augmentation, using an algorithm that
tolerates negative edge weights

Reverse residual edges carry negative cost by construction (see
above), so a shortest-path algorithm that assumes non-negative
weights, like plain Dijkstra, cannot safely be run directly on this
graph once any flow has been pushed. Bellman-Ford's relaxation
approach makes no such assumption, and successive-shortest-paths
with Bellman-Ford is a textbook-correct combination precisely
because it tolerates the negative reverse edges that this
algorithm's own residual-graph construction necessarily introduces.

## Why always augmenting along the minimum-cost path (rather than,
say, the path with the most spare capacity) guarantees the final
total cost is minimum, not just *some* valid routing of the max flow

This is the successive-shortest-paths theorem: as long as every
augmentation is along a currently-cheapest augmenting path, the flow
after each augmentation is provably a minimum-cost flow *for the
amount of flow pushed so far* - not just locally cheap, but globally
optimal for that flow value at every intermediate step. Since this
invariant holds after every single augmentation, it still holds once
no more augmenting path exists and the flow has become maximum,
which is exactly what makes the final result both maximum *and*
minimum-cost, not merely one or the other.
"""

from __future__ import annotations

__all__ = ["MinCostMaxFlow"]


class _Edge:
    __slots__ = ("to", "capacity", "cost", "flow")

    def __init__(self, to, capacity, cost):
        self.to = to
        self.capacity = capacity
        self.cost = cost
        self.flow = 0


class MinCostMaxFlow:
    """A directed graph with per-edge capacity and per-unit cost,
    supporting a minimum-cost maximum-flow computation between any
    source and sink."""

    def __init__(self, num_nodes):
        self.num_nodes = num_nodes
        self._adjacency = [[] for _ in range(num_nodes)]
        self._edges = []

    def add_edge(self, u, v, capacity, cost):
        """Adds a directed edge `u -> v` with the given capacity
        and per-unit cost, plus its reverse residual edge."""
        forward = _Edge(v, capacity, cost)
        backward = _Edge(u, 0, -cost)
        self._edges.append(forward)
        self._edges.append(backward)
        forward_index = len(self._edges) - 2
        backward_index = len(self._edges) - 1
        self._adjacency[u].append(forward_index)
        self._adjacency[v].append(backward_index)
        return forward_index

    def _bellman_ford(self, source, sink):
        distance = [float("inf")] * self.num_nodes
        distance[source] = 0
        parent_edge = [-1] * self.num_nodes
        in_queue = [False] * self.num_nodes

        queue = [source]
        in_queue[source] = True

        while queue:
            next_queue = []
            for u in queue:
                in_queue[u] = False
                for edge_index in self._adjacency[u]:
                    edge = self._edges[edge_index]
                    if edge.capacity - edge.flow <= 0:
                        continue
                    v = edge.to
                    if distance[u] + edge.cost < distance[v]:
                        distance[v] = distance[u] + edge.cost
                        parent_edge[v] = edge_index
                        if not in_queue[v]:
                            next_queue.append(v)
                            in_queue[v] = True
            queue = next_queue

        if distance[sink] == float("inf"):
            return None, None
        return distance[sink], parent_edge

    def solve(self, source, sink):
        """Returns `(max_flow, min_cost)` between `source` and
        `sink`."""
        total_flow = 0
        total_cost = 0

        while True:
            path_cost, parent_edge = self._bellman_ford(source, sink)
            if path_cost is None:
                break

            bottleneck = float("inf")
            node = sink
            while node != source:
                edge_index = parent_edge[node]
                edge = self._edges[edge_index]
                bottleneck = min(bottleneck, edge.capacity - edge.flow)
                node = self._edges[edge_index ^ 1].to

            node = sink
            while node != source:
                edge_index = parent_edge[node]
                self._edges[edge_index].flow += bottleneck
                self._edges[edge_index ^ 1].flow -= bottleneck
                node = self._edges[edge_index ^ 1].to

            total_flow += bottleneck
            total_cost += bottleneck * path_cost

        return total_flow, total_cost

    def edge_flow(self, edge_index):
        """Returns the flow currently carried by the edge added at
        `edge_index` (as returned by `add_edge`)."""
        return self._edges[edge_index].flow
