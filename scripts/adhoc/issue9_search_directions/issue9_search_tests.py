# Date: 2026-12-31
# Issue: realmarcin/MAK #9 (directions after an accepted move), #30 (the mask and the mode of a move),
#        #66 (the stop after a forced shave), #67 (limits during shaving), #69 (walltime, move limit and a
#        final stop) and #72 (additions above the maximum).
# Purpose: the tests that issue9_run_tests.sh starts. Every case is a run of Miner or MinerFast in a JVM of
#          its own, with real R; the score of every block is given by the test. A check names the step of the
#          change and the issue that it belongs to, so that a table of the steps can be made from the output.
# Inputs:  environment ISSUE9_*, set by the runner; optional arguments: names of the only cases to run.
# Outputs: PASS, FAIL and OBSERVED lines and a total on standard output; ISSUE9_WORK with one directory a run.
# Usage:   through issue9_run_tests.sh
import glob
import os
import sys

import issue9_harness as h

TOTAL = {True: 0, False: 0}
CASES = []


def check(ok, tag, what, seen: object = ''):
    TOTAL[bool(ok)] += 1
    print('%s [%s] %s%s' % ('PASS' if ok else 'FAIL', tag, what, '' if ok else '; seen: %s' % str(seen)[:1000]), flush=True)


def case(f):
    CASES.append(f)
    return f


def additive(good_g, good_e, gain=0.03, loss=0.02):
    """Every good member adds to the score and every other one takes from it"""
    G, X = set(good_g), set(good_e)
    return lambda g, e: 0.3 + gain * (len(G & set(g)) + len(X & set(e))) - loss * (len(set(g) - G) + len(set(e) - X))


def only(scores, other=0.1):
    """The scores of a few blocks; every other block has the score other"""
    known = {h.block(b): v for b, v in scores.items()}
    return lambda g, e: known.get((g, e), other)


def rough(a, b, c):
    """Scores with many local best blocks"""
    return lambda g, e: 0.4 + ((a * sum(x * x for x in g) + b * sum(x ** 3 for x in e) + c * sum(g) * sum(e)) % 101) / 400.0 + 0.02 * (len(g) + len(e))


def pair(name, *args, **kw):
    """The same run with both miners"""
    return [(m, h.POOL.submit(h.run, name, m, *args, **kw)) for m in kw.pop('miners', h.MINERS)]


def sizes(r):
    return [(len(m[0][0]), len(m[0][1])) for m in r.moves]


def sound(r, m, what, p):
    """What holds for every run: it ends, no block comes twice, and no move takes a block over a limit"""
    p = dict(h.DEFAULTS, **p)
    check(r.status == 0 and r.moves, 'all', '%s, %s: the run ends with status 0 and a trajectory' % (m, what), r.seen() + r.out[-300:])
    for moves in r.starts:
        blocks = [x[0] for x in moves]
        check(len(set(blocks)) == len(blocks), 'all', '%s, %s: no block comes twice in the trajectory' % (m, what), r.seen())
        bad = []
        for old, new in zip(moves, moves[1:]):
            (g0, e0), (g1, e1) = [(len(b[0]), len(b[1])) for b in (old[0], new[0])]
            if (g1 < g0 and g1 < p['IMIN']) or (e1 < e0 and e1 < p['JMIN']):
                bad.append((new[1], g1, e1))
            if p['OVERRIDE_SHAVING'] == 'false' and ((g1 > g0 and g1 > p['IMAX']) or (e1 > e0 and e1 > p['JMAX'])):
                bad.append((new[1], g1, e1))
        check(not bad, 'step1 #67 #72', '%s, %s: no move takes the block under a minimum or over a maximum' % (m, what), (bad, r.seen()))


B3 = ((1, 2, 3), (1, 2, 3))


def name_of(genes, exps):
    return h.name((tuple(range(1, genes + 1)), tuple(range(1, exps + 1))))


@case
def refused_then_profitable():
    # the start is far from every limit; both deletions are tried first, then e+, then g+
    s = only({'1,2,3,4,5,6/1,2,3,4,5,6': 0.5, '1,2,3,4,5,6/1,2,3,4,5,6,7': 0.55, '1,2,3,4,5/1,2,3,4,5,6,7': 0.6})
    p = dict(INITPA=0, INITPG=0, PG=0)
    runs = pair('refused-then-profitable', s, ((1, 2, 3, 4, 5, 6), (1, 2, 3, 4, 5, 6)), 'S', genes=8, exps=8, **p)
    yield
    for m, f in runs:
        r = f.result()
        sound(r, m, 'a refused deletion that an addition makes profitable', p)
        check(r.last and r.last[0] == ((1, 2, 3, 4, 5), (1, 2, 3, 4, 5, 6, 7)), 'step3 #9', '%s: the deletion refused before an accepted addition is tried again after it, and accepted' % m, r.seen())


@case
def end_of_single_stage():
    holes = [(2, 4), (5, 1), (5, 2), (5, 3), (6, 5), (3, 6), (4, 6), (1, 6), (2, 6)]
    runs = []
    for i, (a, b, c) in enumerate([(17, 29, 7), (5, 3, 11), (13, 41, 2), (23, 6, 19), (31, 8, 3), (12, 25, 14), (9, 2, 37), (47, 15, 4)]):
        for missing in ((), holes) if i < 4 else ((),):
            what = 'scores %d%s' % (i + 1, ' with missing data' if missing else '')
            data = h.matrix(7, 6, set(missing))
            runs.append((what, data, pair('end-of-S-%d%s' % (i + 1, '-na' if missing else ''), rough(a, b, c), ((1, 2, 3, 4), (1, 2, 3)), 'S', data=data, MAXMOVES=1000), rough(a, b, c)))
    yield
    for what, data, two, score in runs:
        for m, f in two:
            r = f.result()
            sound(r, m, 'S, ' + what, {})
            if not r.moves:
                continue
            last, value = r.last[0], score(*r.last[0])
            visited = {x[0] for x in r.moves}
            # an addition with the same score is accepted by Miner and not by MinerFast: the acceptance is not part of the change
            better = [(d, h.name(n), round(score(*n), 4)) for d, n in h.neighbours(last, 7, 6, h.DEFAULTS, data)
                      if n not in visited and (round(score(*n), 6) > round(value, 6) or (m == 'Miner' and d[1] == '+' and round(score(*n), 6) == round(value, 6)))]
            check(not better, 'step3 #9', '%s, S, %s: at the end no one-member change would be accepted' % (m, what), (better, r.seen()))


@case
def rounds():
    best = only({'1,2,3/1,2,3': 0.5})
    runs = [(q, pair('first-stage-%s' % ('lower-' if q.islower() else 'upper-') + q, best, B3, q)) for q in 'Nn']
    far = [(q, pair('first-stage-far-%s' % ('lower-' if q.islower() else 'upper-') + q, additive(range(1, 6), range(1, 6)), ((1, 2, 7), (1, 2, 6)), q)) for q in 'Nn']
    wide = only({h.name((tuple(range(1, 6)), tuple(range(1, 6)))): 0.5})
    batch = [(q, [('Miner', h.POOL.submit(h.run, 'first-stage-%s' % ('lower-' if q.islower() else 'upper-') + q, 'Miner', wide, (tuple(range(1, 6)), tuple(range(1, 6))), q, genes=8, exps=8))]) for q in 'Oo']
    yield
    for q, two in runs + batch:
        for m, f in two:
            r = f.result()
            sound(r, m, '%s as the first stage' % q, {})
            others = [b for b in r.scored if b != r.moves[0][0]] if r.moves else []
            twice = sorted({h.name(b) for b in others if others.count(b) > 1})
            check(len(r.moves) == 1 and others and not twice, 'step3 #9', '%s, %s as the first stage: a round without an accepted move is the last one; the starting block is not a move' % (m, q), (len(others), twice[:3], r.seen()))
    for q, two in far:
        for m, f in two:
            r = f.result()
            sound(r, m, '%s with moves' % q, {})
            check(r.last and r.last[0] == ((1, 2, 3, 4, 5), (1, 2, 3, 4, 5)), 'step3 #9', '%s, %s: the rounds go to the best block' % (m, q), r.seen())


@case
def minimum_is_maximum():
    g4, e3 = (1, 2, 3, 4), (1, 2, 3)
    one = dict(IMIN=4, IMAX=4, MAXMOVES=20)
    two = dict(JMIN=3, JMAX=3, MAXMOVES=20)
    a = pair('imin-is-imax', additive([1], range(1, 7)), (g4, e3), 'S', **one)
    b = pair('jmin-is-jmax', additive(range(1, 8), [1]), (g4, e3), 'S', **two)
    c = pair('imin-is-imax-above', additive([1], range(1, 7)), (tuple(range(1, 9)), e3), 'S', genes=8, **one)
    yield
    for m, f in c:
        r = f.result()
        sound(r, m, 'IMIN equal to IMAX, a start above', one)
        check(sizes(r) and sizes(r)[-1][0] == 4 and min(x for x, _ in sizes(r)) == 4, 'step1 #66 #67', '%s: with IMIN equal to IMAX a start above is shaved to that size and no further' % m, r.seen())
        check(sizes(r) and sizes(r)[-1] == (4, 6), 'step3 #9 #66', '%s: and then the experiments move to the best block' % m, r.seen())
    for m, f in a:
        r = f.result()
        sound(r, m, 'IMIN equal to IMAX', one)
        check(r.moves and all(x == 4 for x, _ in sizes(r)), 'step1 #67', '%s: with IMIN equal to IMAX no gene is shaved off' % m, r.seen())
    for m, f in b:
        r = f.result()
        sound(r, m, 'JMIN equal to JMAX', two)
        check(r.moves and all(x == 3 for _, x in sizes(r)), 'step1 #67', '%s: with JMIN equal to JMAX no experiment is shaved off' % m, r.seen())


@case
def above_both():
    p = dict(IMAX=5, JMAX=4)
    runs = pair('above-both', additive(range(1, 8), range(1, 7)), (tuple(range(1, 8)), tuple(range(1, 7))), 'S', **p)
    # no shave has a score: the axis is drawn once, and the other deletion follows without a draw
    blind = [pair('above-both-no-score-%d' % k, lambda g, e: 0.5 if len(g) == 7 and len(e) == 6 else float('nan'), (tuple(range(1, 8)), tuple(range(1, 7))), 'S', seed=k, **p) for k in range(1, 7)]
    yield
    for k, two in enumerate(blind, 1):
        for m, f in two:
            r = f.result()
            check(len(r.moves) == 1 and len(r.stages) == 1 and ', 2 proposals; ended by: shaving blocked' in r.stages[0], 'step1 #67', '%s, seed %d: above both maxima each deletion is tried once' % (m, k), (len(r.draws), r.seen()))
    for m, f in runs:
        r = f.result()
        sound(r, m, 'a start above both maxima', p)
        got = sizes(r)
        check(got and min(x for x, _ in got) <= 5 and min(y for _, y in got) <= 4, 'step1 #66 #67', '%s: a start above both maxima is shaved on both axes, although every shave lowers the score' % m, r.seen())
        check(got and got[-1][0] <= 5 and got[-1][1] <= 4, 'step1 #66 #67', '%s: a start above both maxima ends within them' % m, r.seen())


@case
def protected_and_fixed():
    grow = dict(GENE_GROW='true', IMAX=4, MAXMOVES=-1)
    a = pair('protected-visited', additive(range(1, 8), []), B3, 'S', **grow)
    one = dict(GENE_GROW='true', IMAX=7, MAXMOVES=-1)
    group = pair('protected-visited-batch', additive(range(1, 8), []), ((1, 2, 3), (1, 2, 3, 4)), 'B', env=dict(ISSUE9_GROUPS='if (Ig == 1) list(4:7) else list()'), **one)
    whole = dict(GENE_GROW='true', IMAX=3)
    b = pair('protected-at-maximum', additive([1], range(1, 6)), B3, 'S', **whole)
    fixed = dict(FIX_GENES='true', IMAX=3)
    c = pair('fixed-at-maximum', additive([1], range(1, 6)), B3, 'S', **fixed)
    both = dict(FIX_GENES='true', IMAX=3, JMAX=4)
    above = dict(GENE_GROW='true', IMAX=2)
    b2 = pair('protected-above-maximum', additive([1], range(1, 6)), B3, 'S', **above)
    over = dict(FIX_GENES='true', IMAX=2)
    c2 = pair('fixed-above-maximum', additive([1], range(1, 6)), B3, 'S', **over)
    d = pair('fixed-and-shaving', additive([], range(1, 6)), ((1, 2, 3), (1, 2, 3, 4, 5)), 'S', **both)
    yield
    for m, f in a:
        r = f.result()
        sound(r, m, 'a deletion whose only candidate is a visited block', grow)
        check(r.last and all({1, 2, 3} <= set(x[0][0]) for x in r.moves) and sizes(r)[-1][0] == 4, 'step4 #30', '%s: a deletion whose only candidate is a visited block does not keep the search going, without a limit on the moves' % m, r.seen())
    for m, f in group:
        r = f.result()
        sound(r, m, 'a batch that was added and could only be taken off again', one)
        check(sizes(r) == [(3, 4), (7, 4)], 'all', '%s, B: a deletion that leads only to the block before is refused, and the stage ends' % m, r.seen())
    for (two, p, what) in ((b, whole, 'wholly protected genes at the maximum'), (c, fixed, 'fixed genes at the maximum'),
                           (b2, above, 'wholly protected genes above the maximum'), (c2, over, 'fixed genes above the maximum')):
        for m, f in two:
            r = f.result()
            sound(r, m, what, p)
            check(r.last and r.last[0] == ((1, 2, 3), (1, 2, 3, 4, 5)), 'step1 #67', '%s, %s: the genes stay and the experiments move' % (m, what), r.seen())
    for m, f in d:
        r = f.result()
        sound(r, m, 'fixed genes and experiments above the maximum', both)
        check(r.moves and all(x[0][0] == (1, 2, 3) for x in r.moves), 'step1 #67', '%s: fixed genes stay while experiments are shaved' % m, r.seen())


@case
def worse_shave():
    def s(g, e):
        if len(g) == 7:
            return 0.6 if e == (1, 2, 3) else 0.1
        return 0.4 + 0.05 * len(e) if len(g) == 6 else 0.1
    p = dict(IMAX=6)
    runs = pair('worse-shave', s, (tuple(range(1, 8)), (1, 2, 3)), 'S', **p)
    yield
    for m, f in runs:
        r = f.result()
        sound(r, m, 'a shave that lowers the score', p)
        check(len(r.moves) > 1 and r.moves[1][1] == 'g-' and r.moves[1][2] < r.moves[0][2], 'all', '%s: a block above the maximum is shaved although the score gets worse' % m, r.seen())
        check(len(r.moves) > 2, 'step1 #66', '%s: the search goes on from the shaved block' % m, r.seen())
        check(r.last and sizes(r)[-1] == (6, 6), 'step3 #9 #66', '%s: and from there it reaches the best block' % m, r.seen())


@case
def at_the_maximum():
    """A block at its maximum is within the bounds: it is not shaved, and so the search cannot go back and forth between shaves and additions"""
    def s(g, e):
        return 0.3 + 0.03 * len(g) + 0.01 * sum(g) / 7 + 0.03 * len(e)

    p = dict(IMAX=5, JMAX=6, MAXMOVES=-1)
    a = pair('grows-to-maximum', s, B3, 'S', **p)
    near = dict(IMAX=7, JMAX=6, MAXMOVES=-1)
    b = pair('stays-at-maximum', only({'1,2,3,4,5,6,7/1,2,3,4,5,6': 0.6}, 0.5), (tuple(range(1, 8)), tuple(range(1, 7))), 'S', **near)
    q = dict(IMAX=5, MAXMOVES=-1)
    c = pair('shave-without-score', lambda g, _: 0.5 if len(g) == 7 else float('nan'), (tuple(range(1, 8)), (1, 2, 3)), 'S', **q)
    yield
    for m, f in a:
        r = f.result()
        sound(r, m, 'a search that grows to the maximum', p)
        check(sizes(r) and sizes(r)[-1] == (5, 6) and all(y[2] >= x[2] for x, y in zip(r.moves, r.moves[1:])), 'step4 #30 #66', '%s: a search that grows to the maximum ends there, on its best block' % m, r.seen())
    for m, f in b:
        r = f.result()
        sound(r, m, 'a start at both maxima', near)
        check(len(r.moves) == 1, 'step1 #66', '%s: a start at both maxima that no change makes better is left as it is' % m, r.seen())
    for m, f in c:
        r = f.result()
        sound(r, m, 'a shave without a candidate that has a score', q)
        check(len(r.moves) == 1 and (not r.stages or r.stages[0].endswith('ended by: shaving blocked')), 'step1 #67', '%s: a shave without a candidate that has a score ends the stage' % m, r.seen())


@case
def too_large_a_group():
    p = dict(IMAX=7)
    start = ((1, 2, 3), (1, 2, 3, 4))
    s = additive(range(1, 10), range(1, 5))
    given = dict(ISSUE9_GROUPS='if (Ia == 1 && Ig == 1 && length(Ii) == 3) list(4:8) else list()')
    a = pair('group-too-large', s, start, 'B', genes=9, env=given, **p)
    fits = dict(ISSUE9_GROUPS='if (Ia == 1 && Ig == 1 && length(Ii) == 3) list(4:7) else list()')
    b = pair('group-that-fits', s, start, 'B', genes=9, env=fits, **p)
    data = h.matrix(9, 6)
    for i in range(4, 8):
        data[i] = list(data[3])
    c = pair('group-with-ties', s, start, 'B', genes=9, data=data, **p)
    other = dict(JMAX=7)
    d = pair('group-too-large-experiments', additive(range(1, 5), range(1, 10)), ((1, 2, 3, 4), (1, 2, 3)), 'B', genes=5, exps=9,
             env=dict(ISSUE9_GROUPS='if (Ia == 1 && Ig == 0 && length(Jj) == 3) list(4:8) else list()'), **other)
    over = dict(OVERRIDE_SHAVING='true', IMAX=7)
    e = pair('group-too-large-override', s, start, 'B', genes=9, env=given, **over)
    yield
    for two, q, what in ((a, p, 'a group of genes one too large'), (c, p, 'genes with the same values, one too many for the block'), (d, other, 'a group of experiments one too large')):
        for m, f in two:
            r = f.result()
            sound(r, m, what, q)
            asked = [x for x in r.batches if x[2] == '1' and any(len(y.split(',')) == 5 for y in x[5].split(';'))]
            check(bool(asked), 'all', '%s, %s: R gives the group' % (m, what), r.batches[:4])
            check(r.moves and all(x <= q.get('IMAX', 99) and y <= q.get('JMAX', 99) for x, y in sizes(r)), 'step1 #72', '%s, %s: the group is refused' % (m, what), r.seen())
    for m, f in b:
        r = f.result()
        sound(r, m, 'a group that fits exactly', p)
        check(sizes(r) and max(x for x, _ in sizes(r)) == 7, 'step1 #72', '%s: a group that takes the block to its maximum is accepted' % m, r.seen())
    for m, f in e:
        r = f.result()
        sound(r, m, 'a group too large with OVERRIDE_SHAVING', over)
        check(sizes(r) and sizes(r)[-1][0] >= 8, 'step1 #72', '%s: with OVERRIDE_SHAVING the maximum does not hold, as before' % m, r.seen())


@case
def time_and_moves():
    s = additive(range(1, 8), range(1, 7))
    slow = dict(ISSUE9_SLEEP='3')
    start = ((1, 2), (1, 2))
    a = pair('deadline', s, start, 'S', env=slow, walltime=2)
    b = pair('deadline-next-stage', s, start, 'sSN', env=slow, walltime=2, N_BLOCK=2)
    c = [(q, k, pair('limit-%s-%d' % (q.replace('n', 'low-n').replace('s', 'low-s'), k), s, start, q, MAXMOVES=2, N_BLOCK=k)) for q, k in (('S', 1), ('S', 2), ('sS', 1), ('SS', 2), ('N', 1), ('SMs', 1))]
    # r floods the block at random, p and c change it as well, all three without a proposal
    jumps = [(q, pair('limit-then-' + q, s, start, q, MAXMOVES=2)) for q in ('Sr', 'Sp', 'Sc', 'SrS')]
    none = [(q, pair('no-move-' + q, s, start, q, MAXMOVES=0)) for q in ('S', 'Sp')]
    d = pair('no-time-limit', s, start, 'S')
    still = only({'1,2,3/1,2,3': 0.5})
    once, twice_ = (pair('stopped-n-block-%d' % k, still, B3, 'S', N_BLOCK=k) for k in (1, 2))
    yield
    for (m, f), (_, g) in zip(once, twice_):
        r, r2 = f.result(), g.result()
        sound(r2, m, 'N_BLOCK 2', {})
        check(r.scored and r2.scored == r.scored and [x[0] for x in r2.moves] == [x[0] for x in r.moves], 'step2 #69', '%s: a search that has stopped is not started again by N_BLOCK 2' % m, '%d and %d blocks scored; %s' % (len(r.scored), len(r2.scored), r2.seen()))
    for two, what in ((a, 'a deadline that passes in the first proposal'), (b, 'a deadline before the next stage, N_BLOCK 2')):
        for m, f in two:
            r = f.result()
            sound(r, m, what, {})
            check(r.moves and len(r.moves) <= 2, 'step2 #69', '%s, %s: no further proposal is made' % (m, what), r.seen())
    for q, k, two in c:
        for m, f in two:
            r = f.result()
            sound(r, m, 'MAXMOVES 2, %s, N_BLOCK %d' % (q, k), {})
            check(len(r.moves) == 3, 'step2 #69', '%s, MAXMOVES 2, %s, N_BLOCK %d: two moves are accepted and no more' % (m, q, k), r.seen())
            if q in ('SS', 'SMs'):
                rest = [' stage %d (%s), round 0: 0 moves accepted, 0 of them forced shaves, 0 proposals; ended by: move limit' % (i, x) for i, x in enumerate(q[1:], 2)]
                check(len(r.stages) == len(q) and all(x.endswith(y) for x, y in zip(r.stages[1:], rest)), 'step2 #69', '%s, MAXMOVES 2, %s: the stages after the limit propose nothing' % (m, q), r.seen())
            if q not in ('S', 'N'):
                files = glob.glob(os.path.join(r.dir, 't_*%s_%d_toplist.txt' % (q[-1], len(q) - 1)))
                check(len(files) == 1, 'all', '%s, MAXMOVES 2, %s, N_BLOCK %d: the last stage of the sequence names the outputs' % (m, q, k), sorted(os.listdir(r.dir)))
    for q, two in jumps:
        for m, f in two:
            r = f.result()
            check(len(r.starts) == 1 and len(r.moves) == 3, 'step2 #69', '%s, MAXMOVES 2, %s: after the limit no stage changes the block' % (m, q), r.seen())
            files = glob.glob(os.path.join(r.dir, 't_*%s_%d_toplist.txt' % (q[-1], len(q) - 1)))
            check(len(files) == 1, 'all', '%s, MAXMOVES 2, %s: the last stage of the sequence names the outputs' % (m, q), sorted(os.listdir(r.dir)))
    for q, two in none:
        for m, f in two:
            r = f.result()
            check(r.status == 0 and len(r.starts) == 1 and len(r.moves) == 1 and r.last[0] == start, 'step2 #69', '%s, MAXMOVES 0, %s: the run ends with status 0, and the starting block is the only row of the trajectory' % (m, q), r.seen())
            check(len(r.stages) == 1 and r.stages[0].endswith(' (S), round 0: 0 moves accepted, 0 of them forced shaves, 0 proposals; ended by: move limit'), 'step2 #69', '%s, MAXMOVES 0, %s: nothing is proposed, and the stage ends by the move limit' % (m, q), r.seen())
            label = '%s_%d' % (q[-1], len(q) - 1)
            files = [len(glob.glob(os.path.join(r.dir, 't_*' + x))) for x in ('_pre_top100.txt', '_%s_full_top100.txt' % label, '_%s_toplist.txt' % label, '_parameters.txt')]
            check(files == [1, 1, 1, 1], 'all', '%s, MAXMOVES 0, %s: the four output files are written' % (m, q), sorted(os.listdir(r.dir)))
    for m, f in d:
        r = f.result()
        sound(r, m, 'no walltime', {})
        check(sizes(r) and sizes(r)[-1] == (7, 6), 'step3 #9', '%s: without a limit the search goes to the best block' % m, r.seen())


@case
def no_starting_block():
    s = additive(range(1, 8), range(1, 7))
    runs = [(q, pair('n-block-0-' + q, s, B3, q, N_BLOCK=0)) for q in ('S', 'M')]
    yield
    for q, two in runs:
        for m, f in two:
            r = f.result()
            check(r.status == 1 and 'the trajectory is empty' in r.out and 'NullPointerException' not in r.out and not r.starts, 'all', '%s, N_BLOCK 0, %s: the run ends with status 1 and says that the trajectory is empty' % (m, q), (r.seen(), r.out[-400:]))
            check(len(r.stages) == 1 and r.stages[0].endswith(' 0 proposals; ended by: no block'), 'line', '%s, N_BLOCK 0, %s: the stage says that there was no block' % (m, q), r.seen())


@case
def margin():
    s = only({'1,2,3/1,2,3': 0.5, '1,2,3,4/1,2,3': 0.6})
    p = dict(IMAX=6)
    a = pair('margin-single', s, B3, 'S', **p)
    t = only({'1,2,3,4/1,2,3,4': 0.5, '1,2,3/1,2,3,4': 0.6})
    b = pair('margin-single-delete', t, ((1, 2, 3, 4), (1, 2, 3, 4)), 's')
    yield
    for m, f in a:
        r = f.result()
        sound(r, m, 'S, a start within the batch margin of the maximum', p)
        check(r.last and r.last[0] == ((1, 2, 3, 4), (1, 2, 3)), 'step4 #30', '%s, S: the only better block, one gene more, is found within the batch margin of the maximum' % m, r.seen())
    for m, f in b:
        r = f.result()
        sound(r, m, 's, a start within the batch margin of the minimum', {})
        check(r.last and r.last[0] == ((1, 2, 3), (1, 2, 3, 4)), 'step4 #30', '%s, s: the only better block, one gene less, is found within the batch margin of the minimum' % m, r.seen())


@case
def mixed():
    tight = dict(IMAX=6, JMAX=6, PBATCH='0.9')
    a = pair('mixed-no-batch', additive(range(1, 5), range(1, 5)), B3, 'M', **tight)
    b = pair('mixed-with-batch', additive(range(1, 8), range(1, 8)), ((1, 2, 3, 8), (1, 2, 3, 8)), 'M', genes=8, exps=8, PBATCH='0.5')
    c = pair('mixed-lower', additive(range(1, 8), range(1, 8)), ((1, 2, 3, 8), (1, 2, 3, 8)), 'm', genes=8, exps=8, PBATCH='0.5')
    yield
    for m, f in a:
        r = f.result()
        sound(r, m, 'M where the batch mask forbids every direction', tight)
        check(len(r.moves) > 1 and not r.batches, 'step4 #30', '%s, M: where the batch mask forbids every direction the moves are single ones' % m, (r.batches[:3], r.seen()))
    for q, two in (('M', b), ('m', c)):
        for m, f in two:
            r = f.result()
            sound(r, m, '%s with batch moves' % q, {})
            singles = [d for d in r.draws if d[0] == 0.5 and d[1] == 0]
            check(r.batches and singles, 'all', '%s, %s: batch moves and single moves both run' % (m, q), (len(r.batches), len(singles), r.seen()))
    for q, two in (('M', a), ('M', b), ('m', c)):
        for m, f in two:
            r = f.result()
            p = dict(h.DEFAULTS, **(tight if two is a else {}))
            bad = [x[:5] for x in r.batches if not ((x[2] == '0' and int(x[3 if x[1] == '1' else 4]) > p['IMIN' if x[1] == '1' else 'JMIN'] + 3) or
                                                    (x[2] == '1' and int(x[3 if x[1] == '1' else 4]) < p['IMAX' if x[1] == '1' else 'JMAX'] - 3))]
            check(not bad, 'step4 #30', '%s, %s, %s: no batch is asked for where the batch mask forbids it' % (m, q, os.path.basename(r.dir)), (bad[:4], r.seen()))


@case
def probability_of_a_batch():
    s = additive(range(1, 6), range(1, 6))
    big = (tuple(range(1, 5)) + (8,), tuple(range(1, 5)) + (8,))
    # the reader of the parameters puts the members of all blocks together, so both starts have the block of all these members
    two = [((1, 2, 3), (1, 2, 3)), ((4, 5, 8), (4, 5, 8))]
    runs = [(q, given, want, n, pair('pbatch-%s-%s-%d' % (q.replace('m', 'low-m'), given, n), s, two if n > 1 else big, q, genes=8, exps=8, PBATCH=given))
            for q, given, want, n in (('M', '0.2', 0.2, 1), ('BM', '0.2', 0.2, 1), ('MSm', '0.2', 0.2, 2), ('MS', '0.2', 0.2, 2), ('M', '0.0', 0.5, 1), ('M', '1.0', 0.5, 1), ('SM', '', 0.5, 1))]
    pure = pair('pure-stages', s, big, 'BSbs', genes=8, exps=8)
    yield
    for q, given, want, n, two in runs:
        for m, f in two:
            r = f.result()
            what = 'PBATCH %s, %s, %d start%s' % (given or 'empty', q, n, '' if n == 1 else 's')
            sound(r, m, what, {})
            modes = {d[0] for d in r.draws} - {0.0, 1.0, 0.51, 0.53}
            check(modes == {want} and r.out.count('\nTotal time') == n, 'step4 #30', '%s, %s: the mode is drawn with probability %s' % (m, what, want), (modes, r.seen()))
    for m, f in pure:
        r = f.result()
        sound(r, m, 'BSbs', {})
        check(r.draws and {d[0] for d in r.draws} <= {0.0, 1.0, 0.51, 0.53}, 'step4 #30', '%s: stages of one mode draw no mode' % m, {d[0] for d in r.draws})


@case
def line_of_a_stage():
    nan = float('nan')
    fixed = dict(FIX_GENES='true', FIX_EXPS='true')
    above = dict(IMAX=2)
    runs = [(reason, pair('line-' + reason.replace(' ', '-'), s, start, q, **p)) for reason, s, start, q, p in (
        ('no better move', only({'1,2,3/1,2,3': 0.5}), B3, 'S', {}),
        ('no legal move', only({}), B3, 'S', fixed),
        ('no candidate with a score', only({'1,2,3/1,2,3': 0.5}, nan), B3, 'S', {}),
        ('shaving blocked', only({'1,2,3/1,2,3': 0.5}, nan), B3, 'S', above),
        ('move limit', additive(range(1, 8), range(1, 7)), B3, 'S', dict(MAXMOVES=3)),
        ('mixed sample used up', only({name_of(5, 5): 0.5}), (tuple(range(1, 6)), tuple(range(1, 6))), 'M', dict(genes=8, exps=8, PBATCH='0.5')))]
    slow = pair('line-walltime', additive(range(1, 8), range(1, 7)), B3, 'S', env=dict(ISSUE9_SLEEP='3'), walltime=2)
    tight = pair('line-no-legal-batch', only({}), B3, 'B', IMAX=6, JMAX=6)
    two = pair('line-two-stages', additive(range(1, 5), range(1, 5)), B3, 'SM')
    yield
    for reason, runs_of in runs + [('walltime', slow), ('no legal move', tight)]:
        for m, f in runs_of:
            r = f.result()
            check(len(r.stages) == 1 and r.stages[0].endswith('; ended by: ' + reason), 'line', '%s, %s: the stage says why it ended: %s' % (m, os.path.basename(r.dir), reason), r.seen())
    for m, f in two:
        r = f.result()
        did = len(r.moves) - 1
        want = ['end of SM stage 1 (S), round 0: %d moves accepted, 0 of them forced shaves, ' % did, 'end of SM stage 2 (M), round 0: 0 moves accepted, 0 of them forced shaves, ']
        check(len(r.stages) == 2 and all(x.startswith(w) for x, w in zip(r.stages, want)), 'line', '%s: every stage has one line, with its position, letter, round and accepted moves' % m, r.seen())


@case
def twice():
    runs = [[pair('same-seed-%s-%d' % (q, i), rough(17, 29, 7), ((1, 2, 3, 4, 5), (1, 2, 3, 4, 5)), q, genes=8, exps=8) for i in (1, 2)] for q in ('BMS',)]
    yield
    for one, two in runs:
        for (m, a), (_, b) in zip(one, two):
            a, b = a.result(), b.result()
            files = [[x for x in sorted(os.listdir(r.dir)) if x.startswith('t_') or x == 'calls.log'] for r in (a, b)]

            def body(r, x):
                return [y for y in open(os.path.join(r.dir, x)) if 'Runtime' not in y]
            check(files[0] == files[1] and len(files[0]) > 2 and all(body(a, x) == body(b, x) for x in files[0]), 'all', '%s: the same seed twice gives the same files and the same calls to R' % m, files)


def main():
    wanted = sys.argv[1:]
    started = [(f.__name__, f()) for f in CASES if not wanted or f.__name__ in wanted]
    for _, g in started:
        next(g)
    for name, g in started:
        print('== %s ==' % name.replace('_', ' '))
        for _ in g:
            pass
    print('ISSUE9 SEARCH TOTAL pass=%d fail=%d' % (TOTAL[True], TOTAL[False]))
    sys.exit(1 if TOTAL[False] else 0)


if __name__ == '__main__':
    main()
