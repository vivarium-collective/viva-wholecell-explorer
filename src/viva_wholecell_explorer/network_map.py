"""A section of the metabolic network drawn the way global metabolic maps draw a pathway (KEGG's global map; the
layout after Karp and Paley's pathway drawings, and Becker and Rojas'): its metabolites as small circles, each
reaction a line from its main substrate to its main product; a loop of reactions (each step joined to the next and
the last to the first) drawn as a circle; the rest in layers, top to bottom, its lines running only across and down,
a long chain folded back and forth; pieces of a few metabolites in short rows under the rest. Plain Python and
numpy, the same drawing each time.

``draw(net, reactions, primaries, shared)`` -> {"size": [w, h], "mnodes": [[species, x, y]], "rnodes": [[reaction,
x, y]] (each reaction's label, at its line's middle), "edges": [[rnode, mnode, side]] (side: +1 the reaction makes
the metabolite, -1 uses it), "lines": [[rnode, x1, y1, x2, y2, ...]] (a line through those points), "arcs": [[rnode,
cx, cy, r, a0, a1]] (a step of a loop: the circle's arc from angle a0 to a1, radians)}, in canvas units from (0, 0).
"""
from __future__ import annotations

import math
import re
from collections import Counter, defaultdict, deque

HOP = 120.0          # between neighbouring metabolites, in canvas units
LANE = 22.0          # between lines that run across in the same gap between layers
FOLD = 8             # a chain of more metabolites than this is folded
LOCAL = 6            # a metabolite more of a section's reactions use than this: drawn once for each of them
LOOP = (4, 14)       # the shortest and longest loops drawn as circles
SMALL = 3            # a piece of at most this many metabolites goes in the rows under the rest
ROUND = 0.75         # a loop is drawn as a circle when at least this share of its steps run one way round
SEARCH = 200_000      # the most steps spent looking for a section's loops
CARRIER = 10         # two metabolites trading places in at least this many reactions: a carrier and its other form
GAP = HOP * 0.6      # between pieces of a section
RAD = HOP * 0.14     # a metabolite's circle


def _base(sp: str) -> str:
    return sp.rsplit("[", 1)[0] if sp.endswith("]") else sp


def carriers(net: dict, least: int = CARRIER) -> set:
    """Pairs of metabolites that trade places in many reactions ({a, b}: one used, the other made, in at least
    ``least``) -- a carrier and its other form (a quinone and its quinol, a thioredoxin oxidized and reduced, an amino
    group's donor and what is left of it): what a reaction does to something else, not what a pathway is about."""
    n: Counter = Counter()
    for v in net.values():
        S = {_base(sp) for sp, c in v["mets"].items() if c < 0}
        P = {_base(sp) for sp, c in v["mets"].items() if c > 0}
        n.update(frozenset((a, b)) for a in S for b in P if a != b)
    return {pr for pr, k in n.items() if k >= least}


def carbons(formula) -> "int | None":
    """How many carbon atoms a chemical formula has ("C5H11NO2": 5); None for none given, or one that names no fixed
    composition (a repeat "(...)n", a residue "R", a wildcard)."""
    if not formula or not isinstance(formula, str) or re.search(r"[()\[\]*nRX]", formula):
        return None
    toks = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    if "".join(e + n for e, n in toks) != formula.replace(" ", ""):
        return None
    return sum(int(n or 1) for e, n in toks if e == "C")


def _pairs(net: dict, reactions: list, primaries: dict, shared: Counter, carry: set, carbon: "dict | None" = None) -> list:
    """Each reaction's lines: (from, to, reaction), between the substrate and product that carry its backbone.

    Where the metabolites' formulas are known (``carbon``: base -> carbon atoms), a substrate and product are scored by
    the carbon they can share (the fewer of their carbon atoms over the more): a line is drawn only between the best
    matched (valine pairs with 2-oxoisovalerate, C5 and C5, not with alanine, C3; glutamate dehydrogenase's
    2-oxoglutarate with glutamate, not ammonia, which has none), and a pathway's named main metabolites are kept only
    where they are such a pair (a pathway that follows the nitrogen names others). Among equally matched pairs, and
    where formulas are not known, the rules that need no chemistry: the pathway's names; a carrier pair (``carry``) is
    a group passed along where each side has other metabolites (an aminotransferase's glutamate and 2-oxoglutarate),
    never the line, or the reaction's backbone where it leaves a side empty, the line; then the least shared
    metabolites another of the section's reactions also uses (a common metabolite is rarely what a pathway is about;
    one no other reaction here uses joins nothing). A side with no metabolite drawn ends at a point of its own ("~"),
    so every reaction is drawn."""
    carbon = carbon or {}
    here = Counter(_base(sp) for r in reactions for sp in net[r]["mets"])   # how many of the section's reactions use each
    is_carrier = lambda a, b: frozenset((_base(a), _base(b))) in carry      # noqa: E731

    def fit(a, b):
        ca, cb = carbon.get(_base(a)), carbon.get(_base(b))
        if ca is None or cb is None or (ca == 0 and cb == 0):
            return None                                   # not known, or no carbon either side: no chemistry to go by
        return min(ca, cb) / max(ca, cb) if max(ca, cb) else 0.0

    out = []
    for r in reactions:
        m = net[r]["mets"]
        uses, makes = sorted(sp for sp, c in m.items() if c < 0), sorted(sp for sp, c in m.items() if c > 0)
        cand = [(a, b) for a in uses for b in makes]
        fits = {ab: fit(*ab) for ab in cand}
        known = [f for f in fits.values() if f is not None]
        best = max(known) if known else None
        matched = lambda ab: best is None or fits[ab] is None or fits[ab] >= best - 1e-9   # noqa: E731
        pairs = [ab for ab in cand if is_carrier(*ab)]
        held = {x for ab in pairs for x in ab}
        rest_u, rest_m = [x for x in uses if x not in held], [x for x in makes if x not in held]
        passed_on = bool(pairs) and bool(rest_u and rest_m)              # a group passed along, not the backbone
        named = primaries.get(r) or ([], [])
        lines = [(a, b) for a in named[0] for b in named[1] if a in m and b in m and (a, b) in fits and matched((a, b))
                 and not (passed_on and (a in held or b in held))]
        if pairs and not passed_on and best is None:                     # no chemistry: the pair is the backbone
            lines = pairs[:1]
        if not lines:
            pool = [ab for ab in cand if matched(ab)]
            if passed_on:                                                # the passed-on pair is not the line
                pool = [ab for ab in pool if ab[0] not in held and ab[1] not in held] or pool
            # one keeping a metabolite the pathway names first (its own view, where its pair was not the backbone's);
            # then one another reaction here uses too, so the section's reactions join up; of those, the least shared
            mine = set(named[0]) | set(named[1])
            key = lambda ab: (not (set(ab) & mine), sum(here[_base(x)] < 2 for x in ab),   # noqa: E731
                              shared[_base(ab[0])] + shared[_base(ab[1])], ab)
            lines = [min(pool, key=key)] if pool else []
        if not lines:
            lines = [((uses or [f"~{r}<"])[0], (makes or [f"~{r}>"])[0])] if (uses or makes) else [(f"~{r}<", f"~{r}>")]
        for s, p in lines:
            a, b = (s, p) if _base(s) == _base(p) else (_base(s), _base(p))   # a transport: its compartments
            if a != b:
                out.append((a, b, r))
    return out


def _components(nodes, adj) -> list:
    seen, out = set(), []
    for n in nodes:
        if n in seen:
            continue
        comp, q = [], deque([n])
        seen.add(n)
        while q:
            u = q.popleft()
            comp.append(u)
            for v in sorted(adj[u]):
                if v not in seen:
                    seen.add(v)
                    q.append(v)
        out.append(comp)
    return out


def _loops(adj, ways: set) -> list:
    """Loops to draw as circles, each in order round: every loop of a drawable length whose steps mostly run one way
    round (a cycle, not two routes between the same two metabolites; ``ways``: each line's (from, to)), the longest
    first, none sharing a metabolite -- so a cycle with a shortcut across it (the TCA cycle and its glyoxylate shunt)
    is drawn whole, the shortcut a line across it. Where a section has too many loops to go through, the shortest way
    back round each line instead."""
    nodes = sorted(adj)
    at = {n: i for i, n in enumerate(nodes)}
    slack = int((1 - ROUND) * LOOP[1])                           # steps a loop may run the other way, at most
    found, budget = {}, SEARCH
    for s0 in nodes:                                             # each loop from its first metabolite, onwards only
        stack = [(s0, [s0], 0, 0)]
        while stack and budget > 0:
            u, path, fwd, back = stack.pop()
            budget -= 1
            for v in sorted(adj[u]):
                f, bk = fwd + ((u, v) in ways), back + ((v, u) in ways)
                if v == s0 and len(path) >= LOOP[0]:
                    if max(f, bk) >= ROUND * len(path):
                        found.setdefault(frozenset(path), path)
                elif at[v] > at[s0] and v not in path and len(path) < LOOP[1] and min(len(path) - f + 1, len(path) - bk + 1) <= slack:
                    stack.append((v, path + [v], f, bk))
    if budget <= 0:                                              # too many: the shortest way back round each line
        found = {}
        for u in nodes:
            for v in sorted(adj[u]):
                if u >= v:
                    continue
                prev, q = {u: None}, deque([u])
                while q and v not in prev:
                    x = q.popleft()
                    for y in sorted(adj[x]):
                        if y not in prev and not (x == u and y == v):
                            prev[y] = x
                            q.append(y)
                if v in prev:
                    path, x = [], v
                    while x is not None:
                        path.append(x)
                        x = prev[x]
                    steps = list(zip(path, path[1:] + path[:1]))
                    if LOOP[0] <= len(path) <= LOOP[1] and max(sum(st in ways for st in steps),
                                                               sum(st[::-1] in ways for st in steps)) >= ROUND * len(path):
                        found.setdefault(frozenset(path), path)
    chosen, used = [], set()
    for path in sorted(found.values(), key=lambda p: (-len(p), sorted(p))):
        if not used & set(path):
            chosen.append(path)
            used |= set(path)
    return chosen


def _row(ideal: list, w: list, gap: float) -> list:
    """Centres for boxes of widths ``w`` in a row, in order, each as near its ideal as the others let it (runs that
    would overlap set side by side, centred on where they would like to be)."""
    groups: list = []                                            # [first, last, start]
    for i in range(len(w)):
        groups.append([i, i, ideal[i] - w[i] / 2])
        while len(groups) > 1:
            a, b = groups[-2], groups[-1]
            if a[2] + sum(w[a[0]:a[1] + 1]) + gap * (a[1] - a[0] + 1) <= b[2]:
                break
            n = list(range(a[0], b[1] + 1))
            offs, o = [], 0.0
            for t in n:
                offs.append(o)
                o += w[t] + gap
            groups[-2:] = [[a[0], b[1], sum(ideal[t] - w[t] / 2 - off for t, off in zip(n, offs)) / len(n)]]
    xs = []
    for a, b, x in groups:
        for t in range(a, b + 1):
            xs.append(x + w[t] / 2)
            x += w[t] + gap
    return xs


def _layered(nodes: list, edges: list, loose: list, width: dict, height: dict) -> tuple:
    """One connected piece in layers (Sugiyama's method): layers by longest path (a loop in the lines turned round),
    long lines through points of their own in the layers between, orders by the mean of the neighbours' places,
    places as near the neighbours' as the widths allow. ``loose``: lines that do not set the layers (a fold's
    turn). -> ({node: (x, y)}, [[(x, y), ...]] each line's points, in the order of edges + loose)."""
    succ, pred = defaultdict(list), defaultdict(list)
    seen, on, order = set(), set(), []
    out = defaultdict(list)
    for a, b in edges:
        out[a].append(b)
    flip = set()

    def visit(u):                                                # depth first: a line back up the path is turned
        stack = [(u, iter(sorted(out[u], key=str)))]
        seen.add(u)
        on.add(u)
        while stack:
            x, it = stack[-1]
            y = next(it, None)
            if y is None:
                stack.pop()
                on.discard(x)
                order.append(x)
                continue
            if y in on:
                flip.add((x, y))
            elif y not in seen:
                seen.add(y)
                on.add(y)
                stack.append((y, iter(sorted(out[y], key=str))))
    for n in nodes:
        if n not in seen:
            visit(n)
    dag = [(b, a) if (a, b) in flip else (a, b) for a, b in edges]
    for a, b in dag:
        if a != b:
            succ[a].append(b)
            pred[b].append(a)
    rank = {}
    for n in reversed(order):                                    # topological: longest path from the sources
        rank[n] = max((rank[p] + 1 for p in pred[n] if p in rank), default=0)
    for n in order:                                              # a source pulled down next to what it feeds
        if not pred[n] and succ[n]:
            rank[n] = min(rank[s] for s in succ[n]) - 1
    lo = min(rank.values())
    rank = {n: r - lo for n, r in rank.items()}
    # long lines through points of their own; each line's chain of nodes, top to bottom
    chains, nid = [], 0
    layer = defaultdict(list)
    for n in nodes:
        layer[rank[n]].append(n)
    for a, b in dag:
        ch, (ra, rb) = [a], (rank[a], rank[b])
        for r in range(ra + 1, rb):
            d = ("~d", nid)
            nid += 1
            rank[d] = r
            layer[r].append(d)
            width[d], height[d] = 0.0, 0.0
            ch.append(d)
        chains.append(ch + [b])
    up, down = defaultdict(list), defaultdict(list)
    for ch in chains:
        for x, y in zip(ch, ch[1:]):
            down[x].append(y)
            up[y].append(x)
    R = max(layer) + 1
    for r in range(R):
        layer[r].sort(key=lambda n: (str(n),))
    for sweep in range(12):                                      # orders: the mean of the neighbours' places
        rs = range(1, R) if sweep % 2 == 0 else range(R - 2, -1, -1)
        for r in rs:
            nb = up if sweep % 2 == 0 else down
            place = {n: i for i, n in enumerate(layer[r - 1 if sweep % 2 == 0 else r + 1])}
            cur = {n: i for i, n in enumerate(layer[r])}
            key = {n: (sum(place[m] for m in nb[n]) / len(nb[n]) if nb[n] else cur[n]) for n in layer[r]}
            layer[r].sort(key=lambda n: (key[n], cur[n]))
    x = {}
    for r in range(R):
        acc = 0.0
        for n in layer[r]:
            x[n] = acc + width[n] / 2
            acc += width[n] + HOP
    for it in range(24):                                         # places: as near the neighbours' as fits
        rs = range(1, R) if it % 2 == 0 else range(R - 2, -1, -1)
        for r in rs:
            nb = up if it % 2 == 0 else down
            ideal = []
            for n in layer[r]:
                ps = sorted(x[m] for m in nb[n])
                ideal.append((ps[(len(ps) - 1) // 2] + ps[len(ps) // 2]) / 2 if ps else x[n])
            for n, v in zip(layer[r], _row(ideal, [width[n] or 1.0 for n in layer[r]], HOP * 0.6)):
                x[n] = v
    m = min(x.values())
    x = {n: v - m for n, v in x.items()}
    # the gaps: each line's run across a gap in a lane of its own
    runs = defaultdict(list)
    for ci, ch in enumerate(chains):
        for k, (p, q) in enumerate(zip(ch, ch[1:])):
            if abs(x[p] - x[q]) > 1e-6:
                runs[rank[p]].append((min(x[p], x[q]), max(x[p], x[q]), ci, k))
    lane = {}
    nlanes = {}
    for r, rr in runs.items():
        ends: list = []
        for a, b, ci, k in sorted(rr):
            i = next((i for i, e in enumerate(ends) if e < a - LANE), len(ends))
            if i == len(ends):
                ends.append(b)
            else:
                ends[i] = b
            lane[(ci, k)] = i
        nlanes[r] = len(ends)
    y, top = {}, 0.0
    ys, gaps = [], []
    for r in range(R):
        h = max((height[n] for n in layer[r]), default=0.0)
        ys.append(top + h / 2)
        g = max(HOP * 0.8, (nlanes.get(r, 0) + 1) * LANE)
        gaps.append((top + h, g))
        top += h + g
    for n in rank:
        y[n] = ys[rank[n]]
    pts = []
    for ci, ch in enumerate(chains):
        p = [(x[ch[0]], y[ch[0]])]
        for k, (a, b) in enumerate(zip(ch, ch[1:])):
            if (ci, k) in lane:
                g0, g = gaps[rank[a]]
                yc = g0 + g / 2 + (lane[(ci, k)] - (nlanes[rank[a]] - 1) / 2) * LANE
                p += [(x[a], yc), (x[b], yc)]
            p.append((x[b], y[b]))
        pts.append(p)
    for i, (a, b) in enumerate(dag):                             # a turned line drawn the way it runs
        if (b, a) in flip and edges[i] == (b, a):
            pts[i] = pts[i][::-1]
    for a, b in loose:                                           # a fold's turn: down past the layer, across, back
        if a not in x or b not in x:
            continue
        below = rank[a] == max(rank[n] for n in nodes)
        off = (height[a] / 2 + HOP * 0.45) * (1 if below or rank[a] > 0 else -1)
        pts.append([(x[a], y[a]), (x[a], y[a] + off), (x[b], y[a] + off), (x[b], y[b])])
    return {n: (x[n], y[n]) for n in nodes}, pts


def _pack(sizes: list, width: float, gap: float) -> list:
    """Top-left corners for boxes of ``sizes``, in order, each at the lowest free spot of a skyline ``width`` wide."""
    sky, out = [(0.0, max(width, max((w for w, _ in sizes), default=0.0)), 0.0)], []
    for w, h in sizes:
        w = max(w, 1.0)                                          # a piece with no width still takes a place
        best = None
        for x0 in sorted({s[0] for s in sky}):
            if x0 + w > sky[-1][1] + 1e-6:
                continue
            y0 = max(s[2] for s in sky if s[0] < x0 + w and s[1] > x0)
            if best is None or y0 < best[1] - 1e-6:
                best = (x0, y0)
        x0, y0 = best
        out.append(best)
        new = []
        for a, b, hh in sky:
            if b <= x0 or a >= x0 + w:
                new.append((a, b, hh))
                continue
            if a < x0:
                new.append((a, x0, hh))
            if b > x0 + w:
                new.append((x0 + w, b, hh))
        new.append((x0, x0 + w, y0 + h + gap))
        sky = sorted(new)
    return out


def draw(net: dict, reactions: list, primaries: dict, shared: Counter, carry: "set | None" = None,
         carbon: "dict | None" = None) -> dict:
    """The section's drawing (see the module); ``shared``: how many of the model's reactions use each metabolite;
    ``carry``: its carrier pairs (carriers); ``carbon``: each metabolite's carbon atoms, where its formula is known."""
    pairs = _pairs(net, sorted(reactions), primaries, shared, carry or set(), carbon)
    local = Counter(m for a, b, _ in pairs for m in (a, b))
    adj0 = defaultdict(set)
    for a, b, _ in pairs:
        adj0[a].add(b)
        adj0[b].add(a)
    loops = _loops(adj0, {(a, b) for a, b, _ in pairs})
    on_loop = {m for c in loops for m in c}
    # a metabolite too busy even here (not on a loop): drawn once for each reaction using it
    node = lambda m, r: f"{m}#{r}" if local[m] > LOCAL and m not in on_loop else m          # noqa: E731
    lines = [(node(a, r), node(b, r), r) for a, b, r in pairs]
    adj = defaultdict(set)
    for a, b, _ in lines:
        adj[a].add(b)
        adj[b].add(a)
    nodes = sorted(adj)
    loop_of = {m: i for i, c in enumerate(loops) for m in c}
    rad = [max(len(c) * HOP / (2 * math.pi), HOP * 0.6) for c in loops]
    pos: dict = {}
    drawn: list = []                                             # (line index, [points]) or (line index, arc)
    pieces = [sorted(c) for c in _components(nodes, adj)]
    small = [c for c in pieces if len(c) <= SMALL and not any(m in loop_of for m in c)]
    big = [c for c in pieces if c not in small]
    boxes = []
    for comp in big:
        cs = set(comp)
        rep = lambda m: ("loop", loop_of[m]) if m in loop_of else m                       # noqa: E731
        members = sorted({rep(m) for m in comp}, key=str)
        width = {n: (2 * rad[n[1]] if isinstance(n, tuple) else 0.0) for n in members}
        height = dict(width)
        # long chains (metabolites joined to two others each) cut every FOLD, every other piece running back up
        inner = [m for m in comp if m not in loop_of and len(adj[m]) == 2]
        dirn, turns = {}, set()
        for ch in _components(inner, {m: adj[m] & set(inner) for m in inner}):
            ends = [m for m in ch if len(adj[m] & set(inner)) == 1]
            if len(ch) <= FOLD or len(ends) != 2:
                continue
            path, prev = [min(ends)], None
            while len(path) < len(ch):
                nxt = sorted(adj[path[-1]] & set(inner) - {prev})[0]
                prev = path[-1]
                path.append(nxt)
            for i, (u, v) in enumerate(zip(path, path[1:])):
                if i // FOLD != (i + 1) // FOLD:
                    turns.add(frozenset((u, v)))
                else:
                    dirn[frozenset((u, v))] = (u, v) if (i // FOLD) % 2 == 0 else (v, u)
        edges, loose, which = [], [], []                         # which: (kind, line, its start as laid out)
        for li, (a, b, r) in enumerate(lines):
            if a not in cs:
                continue
            A, B = rep(a), rep(b)
            if A == B:
                continue
            k = frozenset((a, b))
            if k in turns:
                loose.append((A, B))
                which.append(("loose", li, A))
            else:
                e = dirn.get(k)
                e = (A, B) if e is None else ((A, B) if e == (a, b) else (B, A))
                edges.append(e)
                which.append(("edge", li, e[0]))
        p, routes = _layered(members, edges, loose, width, height)
        eroutes, lroutes = iter(routes[:len(edges)]), iter(routes[len(edges):])
        local_pos = {n: q for n, q in p.items() if not isinstance(n, tuple)}
        # each loop's members round its circle, in order, turned (and flipped) so those with lines out face them
        for i, c in enumerate(loops):
            if ("loop", i) not in p:
                continue
            cx, cy = p[("loop", i)]
            want = {}
            for m in c:
                outs = [o for o in adj[m] if loop_of.get(o) != i]
                if outs:
                    want[m] = math.atan2(sum(p[rep(o)][1] - cy for o in outs), sum(p[rep(o)][0] - cx for o in outs))
            best = None
            for flip in (1, -1):
                for s0 in range(len(c)):
                    ang = {m: -math.pi / 2 + flip * 2 * math.pi * ((j - s0) % len(c)) / len(c) for j, m in enumerate(c)}
                    cost = sum(abs(math.remainder(ang[m] - a, 2 * math.pi)) for m, a in want.items())
                    if best is None or cost < best[0] - 1e-9:
                        best = (cost, ang)
            for m, a in best[1].items():
                local_pos[m] = (cx + rad[i] * math.cos(a), cy + rad[i] * math.sin(a))
            for li, (a, b, r) in enumerate(lines):               # a step of the loop: its arc
                if loop_of.get(a) == loop_of.get(b) == i:
                    a0 = best[1][a]
                    drawn.append((li, ("arc", cx, cy, rad[i], a0, a0 + math.remainder(best[1][b] - a0, 2 * math.pi))))
        for kind, li, first in which:
            a, b, _ = lines[li]
            pts = list(next(eroutes) if kind == "edge" else next(lroutes))
            if first != rep(a):                                  # laid out the other way round
                pts = pts[::-1]
            for end, m in ((0, a), (-1, b)):                     # a loop's member: the line from it, not the centre
                if m in loop_of and m in local_pos and len(pts) > 1:
                    mx, my = local_pos[m]
                    q, nxt = pts[end], (pts[1] if end == 0 else pts[-2])
                    bend = (mx, nxt[1]) if abs(nxt[0] - q[0]) < 1e-6 else (nxt[0], my)
                    pts = [(mx, my), bend] + pts[1:] if end == 0 else pts[:-1] + [bend, (mx, my)]
            drawn.append((li, ("line", pts)))
        boxes.append((comp, local_pos, [len(drawn)]))
        pos.update({m: v for m, v in local_pos.items()})
    # place the big pieces: each its own box, packed on a skyline about square; then the small ones in rows below
    starts = [0] + [b[2][0] for b in boxes]
    extents = []
    for bi, (comp, lp, _) in enumerate(boxes):
        P = list(lp.values()) + [q for li, d in drawn[starts[bi]:starts[bi + 1]] for q in (d[1] if d[0] == "line" else
                                 [(d[1] - d[3], d[2] - d[3]), (d[1] + d[3], d[2] + d[3])])]
        x0, y0 = min(q[0] for q in P), min(q[1] for q in P)
        x1, y1 = max(q[0] for q in P), max(q[1] for q in P)
        extents.append((x0, y0, x1 - x0, y1 - y0))
    area = sum((w + GAP) * (h + GAP) for _, _, w, h in extents)
    width = max([w for _, _, w, _ in extents] + [math.sqrt(area) * 1.2, HOP * 6])
    order = sorted(range(len(boxes)), key=lambda i: (-extents[i][2] * extents[i][3], i))
    at = dict(zip(order, _pack([(extents[i][2], extents[i][3]) for i in order], width, GAP)))
    shift = {}
    for bi in range(len(boxes)):
        x0, y0, _, _ = extents[bi]
        shift[bi] = (at[bi][0] - x0 + HOP / 2, at[bi][1] - y0 + HOP / 2)
    final = list(drawn)
    for bi, (comp, lp, _) in enumerate(boxes):
        dx, dy = shift[bi]
        for m in lp:
            pos[m] = (lp[m][0] + dx, lp[m][1] + dy)
        for t in range(starts[bi], starts[bi + 1]):
            li, d = drawn[t]
            final[t] = (li, ("line", [(q[0] + dx, q[1] + dy) for q in d[1]]) if d[0] == "line"
                        else ("arc", d[1] + dx, d[2] + dy) + d[3:])
    bottom = max([q[1] for q in pos.values()] + [0.0]) + HOP * 0.7
    xx, yy = HOP / 2, bottom
    frag = sum(((len(c) - 1) * HOP * 0.8 + HOP) * HOP * 0.8 for c in small)    # rows about as wide as the rest, or
    right = max([q[0] for q in pos.values()] + [width, math.sqrt(frag) * 1.6])  # as their own area, made wide
    for comp in sorted(small, key=lambda c: (-len(c), c)):
        start = next((m for m in comp if len(adj[m]) <= 1), comp[0])
        seq, seen = [start], {start}
        while len(seq) < len(comp):
            nxt = sorted(adj[seq[-1]] - seen) or sorted(set(comp) - seen)
            seq.append(nxt[0])
            seen.add(nxt[0])
        w = (len(seq) - 1) * HOP * 0.8
        if xx > HOP / 2 and xx + w > right:
            xx, yy = HOP / 2, yy + HOP * 0.6
        for j, m in enumerate(seq):
            pos[m] = (xx + j * HOP * 0.8, yy)
        xx += w + HOP * 0.7
    for li, (a, b, r) in enumerate(lines):
        if a in pos and b in pos and not any(d[0] == li for d in final):
            final.append((li, ("line", [pos[a], pos[b]])))
    # the drawing: metabolites (not the points a side with none ends at), reactions, their lines
    mk = [m for m in sorted(pos) if not m.startswith("~")]
    mi = {m: j for j, m in enumerate(mk)}
    rxs = sorted({r for _, _, r in lines})
    ri = {r: j for j, r in enumerate(rxs)}
    side = lambda r, m: 1 if net[r]["mets"].get(m.split("#")[0], net[r]["mets"].get(next(           # noqa: E731
        (sp for sp in net[r]["mets"] if _base(sp) == m.split("#")[0]), ""), 0)) > 0 else -1
    edges_out, seen_e = [], set()
    for a, b, r in lines:
        for m in (a, b):
            if m in mi and (ri[r], mi[m]) not in seen_e:
                seen_e.add((ri[r], mi[m]))
                edges_out.append([ri[r], mi[m], side(r, m)])
    rnd = lambda v: round(float(v), 1)                                                       # noqa: E731
    out_lines, out_arcs, label = [], [], {}
    for li, d in final:
        r = lines[li][2]
        if d[0] == "line":
            pts = [q for k, q in enumerate(d[1]) if k == 0 or q != d[1][k - 1]]
            out_lines.append([ri[r]] + [rnd(v) for q in pts for v in q])
            if r not in label:
                L = [math.dist(p, q) for p, q in zip(pts, pts[1:])]
                half, acc = sum(L) / 2, 0.0
                for (p, q), l in zip(zip(pts, pts[1:]), L):
                    if acc + l >= half and l:
                        t = (half - acc) / l
                        label[r] = (p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t)
                        break
                    acc += l
                label.setdefault(r, pts[0])
        else:
            _, cx, cy, rr, a0, a1 = d
            out_arcs.append([ri[r], rnd(cx), rnd(cy), rnd(rr), round(a0, 4), round(a1, 4)])
            am = (a0 + a1) / 2
            label.setdefault(r, (cx + rr * math.cos(am), cy + rr * math.sin(am)))
    allp = list(pos.values()) + [q for v in out_lines for q in zip(v[1::2], v[2::2])]
    size = [rnd(max(q[0] for q in allp) + HOP / 2), rnd(max(q[1] for q in allp) + HOP / 2)]
    return {"size": size, "rad": RAD,
            "mnodes": [[m.split("#")[0], rnd(pos[m][0]), rnd(pos[m][1])] for m in mk],
            "rnodes": [[r, rnd(label[r][0]), rnd(label[r][1])] for r in rxs],
            "edges": edges_out, "lines": out_lines, "arcs": out_arcs}
