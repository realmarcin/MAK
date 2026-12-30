#!/usr/bin/env python3
"""Date: 2026-12-30. Issue: realmarcin/MAK #24.
Purpose: tell which smoothed null tables of a finished MAK run are damaged by the two faults of the smoothing
    that issue 24 describes. It compares each smoothed table (*_full.txt, level5.1) with its averaged table
    (*_raw.txt, level4.1). It only reads.
Usage: python3 check_smoothed_tables.py RUN_DIR [MORE_DIRS]    each is searched with its subdirectories, but
    not the set_aside_ directories, which hold the tables of earlier runs. Needs Python 3 and nothing else.
How: both fits, over both sizes (Tps) and over one (sreg), are smoothing splines. At the sizes of the averaged
    table the differences between such a fit and the values it was made from add up to zero, also when each is
    multiplied by its size, whatever the noise. So a table can be told to be the fit of its averaged table, or
    that fit moved by a known amount, up to the digits that were written. It is tried with and without the
    log and the pseudocount.
Verdicts:
    ok               the fit of its averaged table
    SHIFTED          that fit, moved down by the smallest value of the averaged table (the flag of a negative table
                     smoothed before it)
    NOT SHIFTED BACK that fit, moved up by it (a one-row table with a negative value)
    WRONG FIT        not the fit of its averaged table, moved or not: the second fit, which a fitted value below 0
                     or above 1 started; or one of the two tables is of another run
    SCALE<=0         a smoothed 0.5IQR table with a value at or below zero, which gives no valid score
    NOT FINITE       a smoothed value that is not a finite number
    -                not compared; the reason follows
Output: one line for each smoothed table, how often each smoothing log says the second fit was used, a summary.
    Exit 0: every smoothed table was compared and is ok. 1: at least one is damaged. 2: none is known to be
    damaged, but some could not be compared, or there is none."""
import math, os, re, sys

NAME = re.compile(r'^(.*_(median|0\.5IQR))_(raw|full)\.txt$')


def rows(path):
    number = lambda x: float('nan') if x in ('NA', 'null') else float(x)
    with open(path) as f:
        return [[number(x) for x in l.split()] for l in f if l.strip()]


def cells(raw, full):
    """the cells of an averaged table with the smoothed values at the same sizes; an error if they do not fit together"""
    if len(raw) == 2 and len(raw[0]) == len(raw[1]):  # one row of values after the row of sizes
        genes, grid = [int(x) for x in raw[0]], [[r[0] for r in full]]
        exps, values = [0], [raw[1]]
        shape = all(len(r) == 1 for r in full)
    else:
        head = [x for x in raw[0] if x == x]  # the first cell is empty, or NaN
        genes, exps, values, grid = [int(x) for x in head], [int(r[0]) for r in raw[1:]], [r[1:] for r in raw[1:]], full
        shape = len(full) == exps[-1] - exps[0] + 1
    if not shape or any(len(r) != genes[-1] - genes[0] + 1 for r in grid):
        raise ValueError('the sizes of the two tables differ')
    if any(len(r) != len(genes) for r in values):
        raise ValueError('the averaged table has rows of different lengths')
    return [(e, g, values[i][j], grid[e - exps[0]][g - genes[0]]) for i, e in enumerate(exps) for j, g in enumerate(genes)]


def is_fit(z, move):
    """True when the smoothed values, moved by an amount, are a spline fit of the averaged ones"""
    low = min(a for _, _, a, _ in z)
    shift = -low if low < 0 else 0.0
    above = [a + shift for _, _, a, _ in z if a + shift > 0]
    pseudo = min(above) / 1000 if above else 0.0
    middle = lambda v: ((max(v) + min(v)) / 2.0, (max(v) - min(v)) / 2.0 or 1.0)
    (e0, e1), (g0, g1) = middle([c[0] for c in z]), middle([c[1] for c in z])
    for p in (pseudo, 0.0):
        for log in (False, True):
            r = []
            for e, g, a, b in z:
                x, y = a + shift + p, b + move + shift
                digits = 1e-6 * (abs(b) + abs(move))  # seven digits are written
                if log:
                    if x <= 0 or y <= 0:
                        break
                    x, y, digits = math.log(x), math.log(y), digits / y
                r.append((y - x, digits + 1e-7 * abs(x), (e - e0) / e1, (g - g0) / g1))
            else:
                room = sum(t[1] for t in r)
                if all(abs(sum(t[0] * w(t) for t in r)) <= room for w in (lambda _: 1.0, lambda t: t[2], lambda t: t[3])):
                    return True
    return False


def compare(raw, full):
    """the verdict on one smoothed table against one averaged table, and a note"""
    z = cells(raw, full)
    if not all(math.isfinite(c[2]) for c in z):
        raise ValueError('the averaged table holds a value that is not finite')
    a, b = [c[2] for c in z], [x for r in full for x in r]
    low, high = min(a), max(a)
    note = 'averaged %.4g..%.4g, smoothed %.4g..%.4g' % (low, high, min(b), max(b))
    if is_fit(z, 0.0):
        return 'ok', note
    if is_fit(z, abs(low)):
        return 'SHIFTED', note + ', moved by %.4g' % -abs(low)
    if low < 0 and is_fit(z, low):
        return 'NOT SHIFTED BACK', note + ', moved by %.4g' % -low
    return 'WRONG FIT', note


def main(dirs):
    raw, full, logs = {}, [], []
    for d in dirs:
        for r, ds, fs in os.walk(d):
            ds[:] = sorted(x for x in ds if not x.startswith('set_aside_'))
            for f in sorted(fs):
                m, p = NAME.match(f), os.path.abspath(os.path.join(r, f))
                if m and m.group(3) == 'raw':
                    raw.setdefault(m.group(1), []).append(p)
                elif m:
                    full.append((m.group(1), p))
                elif 'smooth' in f and f.endswith('.out'):
                    logs.append(p)
    damaged = open_ = 0
    for name, path in full:
        found, verdict, note = [], '-', 'not compared: no averaged table of this name was found'
        try:
            q = rows(path)
            values = [x for r in q for x in r]
            if not values:
                raise ValueError('it is empty')
            if not all(map(math.isfinite, values)):
                found.append('NOT FINITE in %d of %d values' % (sum(not math.isfinite(x) for x in values), len(values)))
            elif name.endswith('0.5IQR') and min(values) <= 0:
                found.append('SCALE<=0 in %d of %d values' % (sum(x <= 0 for x in values), len(values)))
            # the averaged tables of the same run: those with the longest path in common
            near = {}
            for p in raw.get(name, []):
                near.setdefault(len(os.path.commonpath([p, path]).split(os.sep)), []).append(p)
            if found and found[0].startswith('NOT'):
                note = ''
            elif near:
                results = [compare(rows(p), q) for p in near[max(near)]]
                verdict, note = next((x for x in results if x[0] == 'ok'), results[0])
        except (ValueError, IndexError) as e:
            verdict, note = '-', 'not compared: %s' % e
        if verdict not in ('ok', '-'):
            found.insert(0, verdict)
        damaged += bool(found)
        open_ += verdict == '-' and not found
        print('%-16s %s  %s' % ('; '.join(found) or verdict, os.path.basename(path), note))
    for p in logs:
        with open(p, errors='replace') as f:
            n = sum('pseudocount2' in l for l in f)
        if n:
            print('log %s: the second fit was used %d times' % (os.path.basename(p), n))
    count = sum(map(len, raw.values()))
    print('%d smoothed tables, %d averaged tables: %d damaged, %d not compared' % (len(full), count, damaged, open_))
    if not full:
        print('NOTHING TO CHECK: no smoothed table (*_median_full.txt, *_0.5IQR_full.txt) was found')
    elif not count:
        print('NO AVERAGED TABLE was found, so nothing could be compared; only values that are not finite and 0.5IQR values at or below zero were looked for')
    return 1 if damaged else 2 if open_ or not full else 0


if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] in ('-h', '--help') or not all(map(os.path.isdir, sys.argv[1:])):
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1:]))
