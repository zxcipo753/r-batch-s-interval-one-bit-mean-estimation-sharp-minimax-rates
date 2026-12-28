#!/usr/bin/env python3
"""Exact finite checks for one-bit mean estimation with batched interval queries."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt, prod


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def changes(seq):
    return sum(a != b for a, b in zip(seq, seq[1:]))


def endpoints():
    # A membership word with s runs can be realized by s real intervals.
    cases = 0
    tight = set()
    for word in product((0, 1), repeat=14):
        runs = (changes((0,) + word + (0,))) // 2
        cuts = sum(a != b for a, b in zip(word[::2], word[1::2]))
        check(cuts <= changes(word) <= 2 * runs, "endpoint count")
        for side in (0, 1):
            check(changes(word[side::2]) <= 2 * runs, "selected atom changes")
        if runs and cuts == 2 * runs:
            tight.add(runs)
        cases += 1
    check(tight == {1, 2, 3}, "need witnesses against one cut per interval")
    for u in range(16, 273):
        q = F(1, 2) + F(2, u)
        check(pow(2*q-1, 2) / (q*(1-q)) <= F(128, pow(u, 2)), "pair chi square")
    print(f"PASS endpoints | {cases} words, 2s attained for s=1,2,3 | 257 pair bounds")


# Three levels with at most two queries each. Sites j have atoms 2j,2j+1.
# Each query toggles at listed odd endpoints. The same history can describe
# disconnected sets of sites. Some histories shorten the last batch.
CELLS = 512
S = 2
MINUS = F(3, 8)
PLUS = 1 - MINUS


def batch(history):
    start, width = 0, CELLS
    for reply in history:
        width //= 8
        start += width * ((0, 0), (1, 0), (1, 1), (0, 1)).index(reply)
    def thresholds(indices):
        return tuple(2*(start+i*(width//8))+1 for i in indices)
    first = thresholds((0 if width == 8 else 1, 3, 5, 7))
    second = thresholds((2, 4, 6))
    if width == 8 and history[-1] == (0, 0):
        return (first,)
    return first, second


def bit(query, x):
    return sum(t <= x for t in query) % 2


def transcript(j, q):
    """Direct transition probabilities with fresh samples at every node."""
    states = {(): F(1)}
    expected = F(0)
    for _ in range(3):
        nxt = {}
        for hist, mass in states.items():
            probabilities = []
            for query in batch(hist):
                a, b = bit(query, 2*j), bit(query, 2*j+1)
                expected += mass * (a != b)
                probabilities.append((1-q)*a + q*b)
            for reply in product((0, 1), repeat=len(probabilities)):
                pr = mass * prod(p if y else 1-p for y, p in zip(reply, probabilities))
                if pr:
                    nxt[hist+(reply,)] = pr
        states = nxt
    check(sum(states.values()) == 1, "transcript mass")
    return states, expected


def tree():
    weighted = [F(0) for _ in range(CELLS)]
    totals = []
    disconnected = False
    budgets = set()
    for tape in product((0, 1), repeat=6):
        weight = pow(MINUS, sum(tape)) * pow(PLUS, 6-sum(tape))
        nodes = {(): list(range(CELLS))}
        total = 0
        for level in range(3):
            nxt = defaultdict(list)
            for hist, sites in nodes.items():
                queries = batch(hist)
                b = len(queries)
                check(all(len(q) <= 2*S for q in queries), "invalid tree query")
                replies = set()
                charge = 0
                disconnected |= sites[-1] - sites[0] + 1 > len(sites)
                for j in sites:
                    cuts = sum(bit(q, 2*j) != bit(q, 2*j+1) for q in queries)
                    weighted[j] += weight * cuts
                    charge += cuts
                    y = tuple(bit(q, 2*j+tape[2*level+i]) for i, q in enumerate(queries))
                    replies.add(y)
                    nxt[hist+(y,)].append(j)
                check(charge <= 2*S*b and len(replies) <= 1+2*S*b, "batch node")
                total += charge
            nodes = nxt
        budgets.update(sum(map(len, h)) for h in nodes)
        check(sum(map(len, nodes.values())) == CELLS, "lost a cell")
        check(total <= pow(1+2*S*6, 3)-1, "pathwise bound")
        totals.append(total)
    check(disconnected and budgets == {5, 6}, "adaptive controls missing")
    check(min(totals) != max(totals), "tape variation missing")
    check(sum(weighted) > 2*S*6, "reject the single-list bound")
    powers = {pow(F(5, 3), i): i for i in range(-6, 7)}
    for j in range(CELLS):
        P, ordinary = transcript(j, MINUS)
        Q, _ = transcript(j, PLUS)
        check(P.keys() == Q.keys() and ordinary == weighted[j], "coupling marginal")
        # KL / log(5/3) is rational here. No atom tape in the observation.
        kl_units = sum(p * powers[p/Q[h]] for h, p in P.items())
        check(kl_units == (1-2*MINUS)*ordinary, "unconditioned KL chain rule")
    print(f"PASS adaptive tree | 64 tapes, {CELLS} exact KL identities, "
          f"charges {min(totals)}..{max(totals)}, mean {sum(weighted)} > {2*S*6}")


def critical_moment():
    count = 0
    largest = F(0)
    for k in (3, 5, 7):
        u = 4 * pow(2, k-1)
        den = 2*k*u*pow(4, k-1)
        pair = []
        for j in range(k):
            for sign in (-1, 1):
                x = sign * pow(2, j)
                z = pow(4, k-1-j)
                pair.append((x, (u-2*x)*z, (u+2*x)*z))
        rest = den - sum(a for _, a, _ in pair)
        pair.append((0, rest, rest))
        for col, theta in ((1, -1), (2, 1)):
            check(min(t[col] for t in pair) > 0, "atom weight")
            check(sum(t[col] for t in pair) == den, "total")
            check(u*sum(t[0]*t[col] for t in pair) == 2*theta*den, "tilted mean")
            check(sum(pow(t[0], 2)*t[col] for t in pair) == den, "raw second moment")
        events = [(0, 0)]
        for _, a, b in pair:
            events += [(x+a, y+b) for x, y in events]
        for a, b in events:
            count += 1
            if a == b:
                continue
            scaled = F(pow(a-b, 2)*k*u*u, b*(den-b))
            check(scaled <= 128, "p=2 set divergence")
            largest = max(largest, scaled)
    check(largest > 1, "p=2 separation missing")
    print(f"PASS p=2 | {count} binary sets, max k*u^2*chi^2 = {largest} <= 128")


def law(center):
    # Includes two remote outliers and an asymmetric central pair.
    offsets = [(-170, F(1, 100000)), (85, F(1, 50000)),
               (-F(1, 3), F(3, 5)), (F(2, 3), F(3, 10)), (0, F(9997, 100000))]
    result = [(center+x, p) for x, p in offsets]
    check(sum(p for _, p in result) == 1, "law mass")
    check(sum(x*p for x, p in result) == center, "law mean")
    check(sum(pow(x-center, 2)*p for x, p in result) <= 1, "law variance")
    return result


def locator():
    cases = 0
    for L, w, mu in [(F(37), F(4), F(1, 7)), (F(2), F(8), F(-2)),
                     (F(63, 2), F(4), F(63, 2)), (F(83), F(6), F(-12))]:
        k = 0
        while pow(2, k)*w < 2*L:
            k += 1
        period = pow(2, k)
        offset = lambda x: (min(L, max(-L, x))+L)/w
        P = law(mu)
        # Between consecutive knots every floor at every atom is constant.
        knots = {F(0), F(period)}
        for x, _ in P:
            knots.update(j-offset(x) for j in range(2*period+1)
                         if 0 < j-offset(x) < period)
        knots = sorted(knots)
        for s in (1, 2, 5, 1000):
            error = ray_error = F(0)
            for left, right in zip(knots, knots[1:]):
                T = (left+right)/2
                wt = (right-left)/period
                J = lambda x: (T+offset(x)) // 1
                target = J(mu)
                center = min(L, max(-L, w*(target+F(1, 2)-T)-L))
                check(abs(center-mu) <= w/2, "grid reconstruction")
                ray_error += wt * sum(abs(J(x)-target)*p for x, p in P)
                for i in range(k+1):
                    digit = (target >> i) & 1
                    masses = defaultdict(F)
                    for x, p in P:
                        block = J(x) >> i
                        if block & 1:
                            masses[(block//2)//s] += p
                    zero = prod(1-p for p in masses.values())
                    bad = zero if digit else 1-zero
                    changed = sum(p for x, p in P if J(x) >> i != target >> i)
                    check(bad <= changed, "grouped OR bound")
                    error += wt*bad
                    cases += 1
            check(ray_error == sum(abs(offset(x)-offset(mu))*p for x, p in P),
                  "ray shift identity")
            check(error <= 2/w and ray_error <= 1/w, "shift bounds")
    print(f"PASS shifted grid | {cases} group/digit checks, exact integration over shifts")


def residual(x, c, h, L):
    radius = (ceil(L/h)+2)*h
    if not -radius <= x < radius:
        return F(0)
    anchor = h*(c//h)
    return (x-anchor+4*h) % (8*h) - 4*h


def representative(x, c, h, L):
    return h*(c//h) + residual(x, c, h, L)


def correction(x, c, h, L):
    return representative(x, c, 2*h, L)-representative(x, c, h, L)


def phase_checks():
    L = F(217, 3)
    cases = 0
    wrong_phase = False
    for h in (F(2), F(8), F(64)):
        d = 2*(ceil(L/(2*h))+2)
        check(2*d+2 <= 2*L/h+14, "piece bound")
        for i in range(-19, 21):
            c = (i+F(2, 3))*h
            for b in range(-d-1, d+1):
                vals = []
                for frac in (0, F(1, 3), F(2, 3)):
                    x = (b+frac)*h
                    f, g = residual(x, c, h, L), correction(x, c, h, L)
                    check(f == residual(x, (i % 8)*h, h, L), "base phase")
                    check(g == correction(x, (i % 16)*h, h, L), "correction phase")
                    wrong_phase |= g != correction(x, (i % 8)*h, h, L)
                    check(-4*h <= f < 4*h and abs(g) <= 13*h, "amplitudes")
                    vals.append(g)
                    cases += 1
                check(vals[0]+vals[2] == 2*vals[1], "affine bins incl. left edge")
    check(wrong_phase, "negative control using only eight correction phases")
    print(f"PASS phase maps | {cases} evaluations, eight-phase increment shortcut rejected")


def measurement(P, fun, h, d, s, A, repeats):
    # Bins -d through d-1 plus two outer rays, grouped in lots of size s.
    # Integrate out uniforms exactly, keeping the two signs independent.
    probs = defaultdict(F)
    for x, mass in P:
        piece = min(2*d+1, max(0, x//h+d+1))
        y = fun(x)
        check(abs(y) <= A, "measurement amplitude")
        for e in (-1, 1):
            probs[(piece//s, e)] += mass * max(0, e*y)/A
    check(all(0 <= v <= 1 for v in probs.values()), "bit probability")
    mean = A * sum(e*v for (_, e), v in probs.items())
    var = pow(A, 2) * sum(v*(1-v) for v in probs.values()) / repeats
    check(mean == sum(p*fun(x) for x, p in P), "signed measurement")
    check(var <= pow(A, 2)*sum(p for x, p in P if fun(x))/repeats, "sparse variance")
    return mean, var


def refinement():
    eta, u, L = F(1, 4), 16, F(291, 2)
    h0, K = 2/eta, 1024/eta
    cases = 0
    saw_bias = False
    scale_counts = []
    for p in (F(3, 2), F(2), F(4)):
        H = h0
        # H^(p-1) >= 28u, after clearing the denominator of p-1.
        while pow(H, (p-1).numerator) < pow(28*u, (p-1).denominator):
            H *= 2
        scale_counts.append((H//h0).bit_length()-1)
        for mu in (-L, -F(17, 3), F(0), F(39, 2), L):
            P = [(x, mass) for x, mass in law(mu) if 0 < abs(x-mu) < 1]
            dist, q = (64, F(1, pow(10, 9))) if p == 4 else (850, F(1, pow(10, 7)))
            P += [(mu-2*dist, q), (mu+dist, 2*q)]
            P += [(mu, 1-sum(mass for _, mass in P))]
            check(sum(x*mass for x, mass in P) == mu, "refinement mean")
            # Bound v^(3/2) by (v + v^2)/2.
            bound = lambda v: (v+v*v)/2 if p == F(3, 2) else pow(v, int(p))
            check(sum(bound(abs(x-mu))*mass for x, mass in P) <= 1, "moment")
            for c in (max(-L, mu-h0), mu, min(L, mu+h0)):
                for s in (1, 2, 7, 1024):
                    c0 = (c//h0 % 8)*h0
                    base = lambda x: residual(x, c0, h0, L)
                    mean, variance = measurement(P, base, h0, ceil(L/h0)+2, s, 4*h0,
                                                 ceil(K*pow(u, 2)*pow(h0, 2)))
                    mean += h0*(c//h0)
                    h = h0
                    while h < H:
                        phase = (c//h % 16)*h
                        g = lambda x: correction(x, phase, h, L)
                        for x in [mu-h, mu+h] + [x for x, _ in P if abs(x-mu) <= h]:
                            check(g(x) == 0, "central cancellation")
                        if p == F(3, 2):
                            square = pow(K*u*u, 2) * h
                            check(square.denominator == 1, "integer radicand")
                            repeats = 1+isqrt(square.numerator-1)
                        else:
                            repeats = ceil(K*u*u*pow(h, 2-int(p)))
                        value, var = measurement(P, g, h, 2*(ceil(L/(2*h))+2), s,
                                                 13*h, repeats)
                        mean += value
                        variance += var
                        h *= 2
                    check(mean == sum(mass*representative(x, c, H, L) for x, mass in P),
                          "telescoping in expectation")
                    check(abs(mean-mu) <= F(1, 4*u), "top bias")
                    check(variance <= 354/(K*u*u), "total variance")
                    saw_bias |= mean != mu
                    cases += 1
    check(saw_bias and 0 in scale_counts, "need nonzero bias and no-increment case")
    print(f"PASS signed refinement | {cases} conditional checks, "
          f"p=3/2,2,4 with {scale_counts} increments")


def strata(P, a, b, bound, mu):
    # All strata away from support points have constant bit probabilities
    # until the next support point. Compress them without rounding.
    n = ceil((b-a)/bound)
    width = (b-a)/n
    breaks = {0, n}
    for x in [mu] + [x for x, p in P]:
        if a <= x < b:
            index = (x-a)//width
            breaks.update((index, index+1))
    breaks = sorted(breaks)
    mean = var = F(0)
    crosses = 0
    for i, j in zip(breaks, breaks[1:]):
        left = a+i*width
        chance = sum(p*min(1, max(0, (x-left)/width)) for x, p in P)
        mean += (j-i)*width*chance
        var += (j-i)*pow(width, 2)*chance*(1-chance)
        if left < mu < left+width:
            check(j-i == 1, "merged crossing")
            crosses += 1
    return mean, var, crosses, n


def rays():
    eta, u = F(1, 4), 16
    H, w = 4*u, eta/(16*pow(u, 2))
    crossings = set()
    total = 0
    saw_bias = False
    for L in (F(1), F(7, 3), F(103)):
        for mu in (-L, F(0), F(1, 3), L):
            P = law(mu)
            mean, var, crosses, n = strata(P, -L-1, L+1, w, mu)
            crossings.add(crosses)
            check(var <= w+w*w, "crossing stratum budget")
            mean -= L+H
            total += n
            D = 1
            while D < H:
                v = F(0)
                for a, b in ((L+D, L+2*D), (-L-2*D, -L-D)):
                    m1, v1, c1, n = strata(P, a, b, w*D, mu)
                    check(c1 == 0, "tail cannot cross mean")
                    mean += m1
                    v += v1
                    total += n
                check(v <= w*pow(D, 2)*sum(p for x, p in P if abs(x-mu) >= D), "tail")
                var += v
                D *= 2
            clip = lambda x: min(L+H, max(-L-H, x))
            check(mean == sum(clip(x)*p for x, p in P), "ray integral")
            check(abs(mean-mu) <= F(1, H) and var <= 4*w, "ray bias and variance")
            saw_bias |= mean != mu
    check(saw_bias and crossings == {0, 1}, "need clipping and both crossing cases")
    print(f"PASS rays | {total} strata integrated by blocks, boundary and interior means")


def parameters():
    for d, k in product((2, 3, 8, 20), range(1, 12)):
        # p=1+1/d. Only use exact powers.
        u = 8*pow(2, k)
        a = pow(u//8, d)
        q = F(4, u*a)
        check(q <= F(1, 4) and 2*q*a*(u//8) == 1, "rare-event moment bound")
    cases = 0
    dominant = set()
    for r, a, z, s in product(range(2, 9), (4, 7, 19), (5, 16, 64, 96),
                              (1, 2, 31, pow(2, 20), pow(2, 120))):
        b = z*r-2*a
        if b < 0:
            continue
        M, u = pow(2, b), pow(2, a)
        # Use base-two logs here. z was chosen for an exact integer rth root.
        check(pow(pow(2, z), r) == M*pow(u, 2), "root")
        for rate in (pow(u, 2), a*pow(u, 2), pow(u, 3)):
            floor = b+1+rate
            extra = F(pow(2, z), s)
            dominant.add(extra > floor)
            B = floor+extra
            h0 = 16*(r+1)
            L = F(M)
            for _ in range(r-1):
                nxt = max(F(h0), L/(s*B))
                check(L/(s*nxt) <= B, "locator cost")
                L = nxt
            check(L == max(h0, M/pow(s*B, r-1)), "radius recurrence")
            check(L*pow(u, 2)/s <= (h0+1)*B, "last budget")
            if r == 2 and s == 1:
                check(pow(extra, 2) == pow(u, 2)*M, "two batches")
            cases += 1
    check(dominant == {False, True}, "crossover coverage")
    print(f"PASS budgets | {cases} cases, both sides of the transition | 44 rare pairs")


if __name__ == "__main__":
    for test in (endpoints, tree, critical_moment, locator, phase_checks,
                 refinement, rays, parameters):
        test()
    print("PASS | All eight groups of finite checks passed.")
