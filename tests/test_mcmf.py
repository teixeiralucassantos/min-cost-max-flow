import random
from collections import deque

from min_cost_max_flow import MinCostMaxFlow


def _plain_max_flow(n, edges, source, sink):
    """Independent Edmonds-Karp max-flow (ignoring cost entirely),
    used only to cross-check the flow *value* MinCostMaxFlow
    reports."""
    cap = [[0] * n for _ in range(n)]
    for u, v, c, _cost in edges:
        cap[u][v] += c

    flow = 0
    while True:
        parent = [-1] * n
        parent[source] = source
        queue = deque([source])
        while queue:
            u = queue.popleft()
            if u == sink:
                break
            for v in range(n):
                if parent[v] == -1 and cap[u][v] > 0:
                    parent[v] = u
                    queue.append(v)
        if parent[sink] == -1:
            break

        bottleneck = float("inf")
        v = sink
        while v != source:
            u = parent[v]
            bottleneck = min(bottleneck, cap[u][v])
            v = u
        v = sink
        while v != source:
            u = parent[v]
            cap[u][v] -= bottleneck
            cap[v][u] += bottleneck
            v = u
        flow += bottleneck

    return flow


class TestMinCostMaxFlow:
    def test_matches_a_hand_computed_optimal_routing(self):
        """A small graph whose cheapest augmenting paths, and
        their exact combined cost, were worked out by hand:
        0-1-2-3 (cost 3) and 0-2-3 (cost 3) are the two cheapest
        unit paths, then 0-1-3 (cost 4) fills the remaining flow,
        for a total of 3 units at cost 10."""
        mcmf = MinCostMaxFlow(4)
        mcmf.add_edge(0, 1, 2, 1)
        mcmf.add_edge(0, 2, 1, 2)
        mcmf.add_edge(1, 2, 1, 1)
        mcmf.add_edge(1, 3, 1, 3)
        mcmf.add_edge(2, 3, 2, 1)

        flow, cost = mcmf.solve(0, 3)
        assert flow == 3
        assert cost == 10

    def test_a_disconnected_source_and_sink_yields_zero_flow(self):
        mcmf = MinCostMaxFlow(3)
        mcmf.add_edge(0, 1, 5, 1)
        flow, cost = mcmf.solve(0, 2)
        assert flow == 0
        assert cost == 0

    def test_matches_an_independent_max_flow_value_and_respects_conservation(self):
        """The strongest available correctness check: across many
        random graphs, the flow *value* is cross-checked against an
        independent, cost-blind Edmonds-Karp max-flow computation
        (since minimum-cost maximum-flow must still be a maximum
        flow), and flow conservation plus capacity limits are
        re-derived directly from each edge's reported flow, not
        merely trusted because the algorithm terminated."""
        rng = random.Random(27)
        for _ in range(60):
            n = rng.randint(2, 8)
            source, sink = 0, n - 1
            if source == sink:
                continue

            mcmf = MinCostMaxFlow(n)
            edges = []
            edge_indices = []
            for _ in range(rng.randint(1, n * 3)):
                u = rng.randint(0, n - 1)
                v = rng.randint(0, n - 1)
                if u == v:
                    continue
                cap = rng.randint(1, 10)
                cost = rng.randint(1, 20)
                idx = mcmf.add_edge(u, v, cap, cost)
                edges.append((u, v, cap, cost))
                edge_indices.append(idx)

            flow, total_cost = mcmf.solve(source, sink)

            assert flow == _plain_max_flow(n, edges, source, sink)

            net_flow = [0] * n
            recomputed_cost = 0
            for idx, (u, v, cap, cost) in zip(edge_indices, edges):
                f = mcmf.edge_flow(idx)
                assert 0 <= f <= cap
                net_flow[u] -= f
                net_flow[v] += f
                recomputed_cost += f * cost

            for node in range(n):
                if node in (source, sink):
                    continue
                assert net_flow[node] == 0

            assert recomputed_cost == total_cost
