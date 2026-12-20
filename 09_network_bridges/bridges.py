"""Historical adjacency, cross-panel comparisons and proposed third-person checks."""
from collections import defaultdict
from itertools import combinations, product


def key(a, b):
    if a == b:
        raise ValueError("Repeated endpoint")
    return tuple(sorted((a, b)))


def graph(people, edges):
    adj = {a: set() for a in people}
    for a, b in edges:
        if a == b:
            raise ValueError("Self link")
        adj[a].add(b)
        adj[b].add(a)
    return adj


def components(adj):
    """Name each connected component after its first identifier."""
    group = {}
    for root in sorted(adj):
        if root in group:
            continue
        todo = [root]
        while todo:
            p = todo.pop()
            if p not in group:
                group[p] = root
                todo.extend(adj[p])
    return group


def between(members, adj, left, right):
    """Shared profiles stay in the paths but are never counted as exclusive."""
    if left == right or set(adj) != set(members):
        raise ValueError("Incompatible panel comparison")
    groups = components(adj)
    first = sorted(i for i, panels in members.items() if left in panels and right not in panels)
    second = sorted(i for i, panels in members.items() if right in panels and left not in panels)
    for a, b in product(first, second):
        if groups[a] != groups[b]:
            yield a, b, ("isolates", "extension", "groups")[int(bool(adj[a])) + int(bool(adj[b]))]


def suggestions(adj):
    """A comparison may have several witnesses. No suggested pair becomes an edge."""
    result = defaultdict(set)
    for middle, links in adj.items():
        for a, b in combinations(sorted(links), 2):
            if b not in adj[a]:
                result[a, b].add(middle)
    return dict(result)


def overlay(adj, extra):
    proposed = {a: set(neighbors) for a, neighbors in adj.items()}
    for a, b in extra:
        if a == b or b in proposed[a]:
            raise ValueError("Expected new distinct endpoints")
        proposed[a].add(b)
        proposed[b].add(a)
    return proposed
