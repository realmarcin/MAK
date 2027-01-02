#!/usr/bin/env python3
"""Date: 2026-12-30, changed 2027-01-02. Issues: realmarcin/MAK #24; #219 and #221 (the fit over the logarithms of
    the sizes, without the small constant); #231 (only fits that were made).
Purpose: tell which smoothed null tables of a finished MAK run are damaged by the two faults of the smoothing
    that issue 24 describes. It compares each smoothed table (*_full.txt, level5.1) with its averaged table
    (*_raw.txt, level4.1). It only reads.
Usage: python3 check_smoothed_tables.py RUN_DIR [MORE_DIRS]    each is searched with its subdirectories, but
    not the set_aside_ directories, which hold the tables of earlier runs. Needs Python 3 and nothing else.
What is compared: a smoothed table and the averaged tables of the same name in the same run. A run is the
    directory that holds level4.1 and level5.1, or one directory with both kinds of tables. Two averaged tables
    of one name, such as in level4.1 and in a copy of it beside it, are both named, and both must fit.
    Only the smoothed values at the sizes that have averages are compared. Of the values between them the check
    knows only whether they are finite and, in a scale table (halfIQR or 0.5IQR), above zero.
How: both fits, over both sizes (Tps) and over one (sreg), are smoothing splines. At the sizes of the averaged
    table the differences between such a fit and the values it was made from add up to zero, also when each is
    multiplied by its size, whatever the noise; for a fit over the logarithms of the sizes, by the logarithm of its
    size. So a table can be told to be the fit of its averaged table, or that fit moved by a known amount, up to the
    digits that were written. The fits that Miner.R has made are tried, and no others. Over the sizes, which was the
    fit of all tables up to issue 219 and is still that of the vectors: with and without the log of the values, and
    with and without the small constant that stayed in the tables up to issue 221. Over the logarithms of the sizes,
    for tables over both sizes: without the constant, and in log only when every averaged value is above zero. In log
    the digits of a value near the lowest one say little. A value whose digits allow more than LIMIT gets no such
    room, so that it cannot cover for the others; with several of them the table is not compared.
Verdicts:
    ok               the fit of its averaged table
    SHIFTED          that fit, moved down by the smallest value of the averaged table (the flag of a negative table
                     smoothed before it)
    NOT SHIFTED BACK that fit, moved up by it (a one-row table with a negative value)
    WRONG FIT        not the fit of its averaged table, moved or not: the second fit, which a fitted value below 0
                     or above 1 started; or one of the two tables is of another run
    UNREADABLE       a smoothed table that is empty, cut off or not a table of numbers
    SCALE<=0         a smoothed halfIQR or 0.5IQR table with a value at or below zero, which gives no valid score
    NOT FINITE       a smoothed value that is not a finite number
    -                not compared; the reason follows
Output: one line for each smoothed table, how often each smoothing log says the second fit was used, a summary.
    Exit 0: every smoothed table was compared and is ok. 1: at least one is damaged. 2: none is known to be
    damaged, but some could not be compared, or there is none."""
import math, os, re, sys

NAME = re.compile(r'^(.*_(median|halfIQR|0\.5IQR))_(raw|full)\.txt$')
ONE_ROW = re.compile(r'_(MAXTF|FEAT|INTER)_(median|halfIQR|0\.5IQR)$')
LIMIT = 0.001


def rows(path, gaps=('', 'NA', 'null')):
    """the numbers of a table; what stands in gaps is read as no number"""
    number = lambda x: float('nan') if x.strip() in gaps else float(x)
    with open(path) as f:
        return [[number(x) for x in l.rstrip('\r\n').split('\t')] for l in f if l.strip()]


def smoothed(path):
    """the numbers of a smoothed table; an error if it is not one"""
    q = rows(path, ('NA',))
    if not q:
        raise ValueError('it is empty')
    if len(set(map(len, q))) > 1:
        raise ValueError('its rows differ in length')
    return q


def run_of(path):
    """the directory of the run: the one that holds the level directory of the file, or else its own"""
    parts = os.path.dirname(path).split(os.sep)
    level = [i for i, x in enumerate(parts) if re.match(r'level\d+\.\d', x)]
    return os.sep.join(parts[:level[-1]] if level else parts)


def cells(raw, full, one_row):
    """the cells of an averaged table with the smoothed values at the same sizes; an error if they do not fit together"""
    if one_row:
        if len(raw) != 2 or len(raw[0]) != len(raw[1]):
            raise ValueError('the averaged table has not a row of sizes and a row of as many values')
        genes, grid = [int(x) for x in raw[0]], [[r[0] for r in full]]
        exps, values = [0], [raw[1]]
        shape = all(len(r) == 1 for r in full)
    else:
        if len(raw) < 2:
            raise ValueError('the averaged table holds no values')
        head = [x for x in raw[0] if x == x]  # the first cell is empty, or NaN
        genes, exps, values, grid = [int(x) for x in head], [int(r[0]) for r in raw[1:]], [r[1:] for r in raw[1:]], full
        shape = len(full) == exps[-1] - exps[0] + 1
    if not shape or any(len(r) != genes[-1] - genes[0] + 1 for r in grid):
        raise ValueError('the sizes of the two tables differ')
    if any(len(r) != len(genes) for r in values):
        raise ValueError('the averaged table has rows of different lengths')
    return [(e, g, values[i][j], grid[e - exps[0]][g - genes[0]]) for i, e in enumerate(exps) for j, g in enumerate(genes)]


def balance(terms, limit):
    """True when the differences can add up to zero as those of a spline fit do, None when that cannot be told.
    terms: difference, what the digits allow it to be off, the two sizes; in log also how far the smoothed value is
    above the lowest it can be, and its digits"""
    sums = [lambda _: 1.0, lambda t: t[2], lambda t: t[3]]
    vague = [t for t in terms if t[1] > limit]
    if len(vague) > 1:
        return None
    rest = [t for t in terms if t[1] <= limit]
    room = sum(t[1] for t in rest)
    if not vague:
        return all(abs(sum(t[0] * w(t) for t in rest)) <= room for w in sums)
    # The digits of one value say too little. It gets no room: the first sum says what its difference must be, that
    # must be possible for its digits, and the other two sums must then hold.
    _, _, x1, x2, log_x, y, digits = vague[0]
    d = -sum(t[0] for t in rest)
    if y + digits <= 0 or d - room > math.log(y + digits) - log_x or (y > digits and d + room < math.log(y - digits) - log_x):
        return False
    return all(abs(sum(t[0] * t[k] for t in rest) + d * at) <= 2 * room for k, at in ((2, x1), (3, x2)))


def is_fit(z, move, one_row):
    """True when the smoothed values, moved by an amount, are a spline fit of the averaged ones, None when that
    cannot be told"""
    low = min(a for _, _, a, _ in z)
    ways = [(float, added, log) for added in (True, False) for log in (False, True)]
    if not one_row and min(min(c[:2]) for c in z) > 0:
        ways += [(math.log, False, log) for log in ((False, True) if low > 0 else (False,))]
    shift = -low if low < 0 else 0.0
    above = [a + shift for _, _, a, _ in z if a + shift > 0]
    pseudo = min(above) / 1000 if above else 0.0
    middle = lambda v: ((max(v) + min(v)) / 2.0, (max(v) - min(v)) / 2.0 or 1.0)
    found = False
    for size, added, log in ways:
        p = pseudo if added else 0.0
        (e0, e1), (g0, g1) = middle([size(c[0]) for c in z]), middle([size(c[1]) for c in z])
        terms = []
        for e, g, a, b in z:
            x, y, at = a + shift + p, b + move + shift, ((size(e) - e0) / e1, (size(g) - g0) / g1)
            digits = 1e-6 * (abs(b) + abs(move))  # seven digits are written
            if not log:
                terms.append((y - x, digits + 1e-7 * abs(x)) + at + (0.0, 0.0, 0.0))
            elif x <= 0 or y <= -digits:
                break
            else:
                room = digits / y if y > 0 else math.inf
                terms.append((math.log(y) - math.log(x) if y > 0 else 0.0, room + 1e-7 * abs(math.log(x))) + at + (math.log(x), y, digits))
        else:
            one = balance(terms, LIMIT if log else math.inf)
            if one:
                return True
            found = None if one is None else found
    return found


def compare(raw, full, one_row):
    """the verdict on one smoothed table against one averaged table, and a note"""
    z = cells(raw, full, one_row)
    if not all(math.isfinite(c[2]) for c in z):
        raise ValueError('the averaged table holds a value that is not finite')
    a, b = [c[2] for c in z], [x for r in full for x in r]
    low, high = min(a), max(a)
    note = 'averaged %.4g..%.4g, smoothed %.4g..%.4g' % (low, high, min(b), max(b))
    fits = [is_fit(z, 0.0, one_row), is_fit(z, abs(low), one_row), low < 0 and is_fit(z, low, one_row)]
    if fits[0]:
        return 'ok', note
    if fits[1]:
        return 'SHIFTED', note + ', moved by %.4g' % -abs(low)
    if fits[2]:
        return 'NOT SHIFTED BACK', note + ', moved by %.4g' % -low
    if fits[0] is None:
        return '-', 'not compared: several values lie so near the lowest one that their digits do not tell; ' + note
    return 'WRONG FIT', note


def judge(name, path, raws):
    """what is wrong with one smoothed table, the verdict of the comparison (ok, a fault, or - for none) and a note"""
    found = []
    try:
        q = smoothed(path)
    except (ValueError, OSError) as e:
        return ['UNREADABLE'], '-', str(e)
    values = [x for r in q for x in r]
    if not all(map(math.isfinite, values)):
        return ['NOT FINITE in %d of %d values' % (sum(not math.isfinite(x) for x in values), len(values))], '-', ''
    if name.endswith(('halfIQR', '0.5IQR')) and min(values) <= 0:
        found.append('SCALE<=0 in %d of %d values' % (sum(x <= 0 for x in values), len(values)))
    if not raws:
        return found, '-', 'not compared: no averaged table of this name in the same run'
    results = []
    for p in raws:
        try:
            v, note = compare(rows(p), q, bool(ONE_ROW.search(name)))
        except (ValueError, IndexError, OSError) as e:
            v, note = '-', 'not compared: %s' % e
        results.append((v, note + (' [%s]' % os.path.relpath(p, run_of(p)) if len(raws) > 1 else '')))
    # the worst counts: a fault before a table that could not be compared, and that before ok
    verdict = min((v for v, _ in results), key=lambda v: {'-': 1, 'ok': 2}.get(v, 0))
    if verdict not in ('ok', '-'):
        found.insert(0, verdict)
    if len(raws) > 1:
        return found, verdict, '%d averaged tables: ' % len(raws) + '; '.join('%s: %s' % r for r in results)
    return found, verdict, results[0][1]


def main(dirs):
    raw, full, logs = {}, {}, []
    for d in dirs:
        for r, ds, fs in os.walk(d):
            ds[:] = sorted(x for x in ds if not x.startswith('set_aside_'))
            for f in sorted(fs):
                # a directory can be given twice, or inside another
                m, p = NAME.match(f), os.path.realpath(r) + os.sep + f
                if m and m.group(3) == 'raw':
                    tables = raw.setdefault((run_of(p), m.group(1)), [])
                    if p not in tables:
                        tables.append(p)
                elif m:
                    full[p] = m.group(1)
                elif 'smooth' in f and f.endswith('.out') and p not in logs:
                    logs.append(p)
    damaged = open_ = 0
    for path, name in full.items():
        found, verdict, note = judge(name, path, raw.get((run_of(path), name), []))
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
        print('NOTHING TO CHECK: no smoothed table (*_median_full.txt, *_halfIQR_full.txt, *_0.5IQR_full.txt) was found')
    elif not count:
        print('NO AVERAGED TABLE was found, so nothing could be compared; only values that are not finite and scales at or below zero were looked for')
    print('Compared were the smoothed values at the sizes that have averages; of the values between them only whether they are finite and, in scale tables, above zero')
    return 1 if damaged else 2 if open_ or not full else 0


if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] in ('-h', '--help') or not all(map(os.path.isdir, sys.argv[1:])):
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1:]))
