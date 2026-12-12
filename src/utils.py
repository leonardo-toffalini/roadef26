import itertools
import json
from pathlib import Path

import networkx as nx


def load_net(path: Path) -> nx.DiGraph:
    data = json.loads(path.read_text())
    return nx.node_link_graph(data, source="from", target="to", edges="links")


def load_demands(path: Path) -> list[dict]:
    return json.loads(path.read_text())["demands"]

def load_waypoints(path: Path) -> dict[tuple[int, int], list[int]]:
    data = json.loads(path.read_text())
    return {
        (entry["d"], entry["t"]): (entry["w"])
        for entry in data["srpaths"]
    }


def down_edges(graph: nx.DiGraph, path: Path, time: int) -> set[tuple[int, int]]:
    scenario = json.loads(path.read_text())
    link_ids = {
        link_id
        for step in scenario["interventions"]
        if step["t"] == time
        for link_id in step["links"]
    }
    return {
        (src, dst)
        for src, dst, attrs in graph.edges(data=True)
        if attrs["id"] in link_ids
    }


def validate_segment(
    graph: nx.DiGraph, source: int, target: int
) -> tuple[bool, float | None]:
    """Return reachability and shortest metric distance for a directed segment."""
    if source not in graph or target not in graph:
        return False, None
    distances = nx.single_source_dijkstra_path_length(
        graph, source=source, weight="metric"
    )
    if target not in distances:
        return False, None
    return True, distances[target]


def split_ratios(
    graph: nx.DiGraph, source: int, target: int
) -> dict[tuple[int, int], float]:
    """
    Calculates ECMP fraction of a unit flow from source to target on shortest paths,
    as described in Section 2 in problem_setting.pdf.
    """
    dist_s = nx.single_source_dijkstra_path_length(graph, source, weight="metric")
    dist_t = nx.single_source_dijkstra_path_length(
        graph.reverse(copy=False), target, weight="metric"
    )
    if target not in dist_s:
        return {}
    shortest = dist_s[target]
    # summed metrics miss equality by a few ulps on longer paths
    tol = 1e-8 * max(1.0, abs(shortest))
    dag = nx.DiGraph()
    for u, v, attrs in graph.edges(data=True):
        if (
            u in dist_s
            and v in dist_t
            and abs(dist_s[u] + attrs["metric"] + dist_t[v] - shortest) <= tol
        ):
            dag.add_edge(u, v)
    flow = {source: 1.0}
    ratios = {}
    for node in nx.topological_sort(dag):
        outs = list(dag.successors(node))
        if not outs or node not in flow:
            continue
        share = flow[node] / len(outs)
        for nxt in outs:
            ratios[(node, nxt)] = share
            flow[nxt] = flow.get(nxt, 0.0) + share
    return ratios


def loads(
    graph: nx.DiGraph,
    demands: list[dict],
    scenario: Path,
    waypoints: dict[tuple[int, int], list[int]] | None = None,
) -> dict[tuple[int, int, int], float]:
    """Load λ(src, dst, t): traffic on the arc divided by its capacity.

    waypoints[(demand index, t)] lists intermediate nodes. A missing entry is ⟨s, t⟩.
    """
    waypoints = waypoints or {}
    slots = max(len(demand["v"]) for demand in demands)
    result = {}
    for time in range(slots):
        active = set(graph.edges) - down_edges(graph, scenario, time)
        live = graph.copy()
        live.remove_edges_from(set(graph.edges) - active)
        traffic = {edge: 0.0 for edge in active}
        cache: dict[tuple[int, int], dict[tuple[int, int], float]] = {}
        for index, demand in enumerate(demands):
            hops = [demand["s"], *waypoints.get((index, time), ()), demand["t"]]
            volume = demand["v"][time]
            for src, dst in itertools.pairwise(hops):
                if (src, dst) not in cache:
                    valid, _ = validate_segment(live, src, dst)
                    if not valid:
                        raise ValueError(
                            f"Invalid segment for demand {index}: "
                            f"{src} -> {dst} is unreachable at t={time}"
                        )
                    cache[(src, dst)] = split_ratios(live, src, dst)
                for edge, share in cache[(src, dst)].items():
                    traffic[edge] += share * volume
        for (src, dst), amount in traffic.items():
            result[(src, dst, time)] = amount / graph.edges[src, dst]["capacity"]
    return result


##t loads the network, traffic demands, and waypoint solutions from JSON files, identifies 
# which links are down at each time step, computes how traffic is split across equal-cost 
# shortest paths using ECMP, and then calculates the load on every active link.
#The loads() function combines the demand volumes, waypoint routes, network failures, 
# ECMP split ratios, and link capacities to return the utilisation of each link at each 
# time step. In short, this file provides the main helper functions used by the other scripts
#  to read the problem data and calculate routing and network loads.
#