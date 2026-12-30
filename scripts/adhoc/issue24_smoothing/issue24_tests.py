#!/usr/bin/env python3
"""Date: 2026-12-30
Issues: realmarcin/MAK #24 (first part: the smoothing of the averaged null tables) and #163 (level 5 leaves
    smoothed tables of an earlier run beside the new ones), with the status of the smoothing from #137.
Purpose: test one Miner.R and one MAK jar. Part 1 runs tpsSmooth1D and tpsSmooth in R, called as MAKflow calls
    them, on tables sampled from known surfaces, and compares every smoothed value with its surface.
Usage: started by issue24_run_tests.sh, which sets the environment below.
Input: ISSUE24_* environment variables: WORK, MINER, REF_MINER (Miner.R of master), R (the program), R_LIBS.
Output: one directory for each case under WORK; one PASS or FAIL line for each check and a total on standard output.
    Exit 0 if all checks pass, 1 if one does not."""
import math, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

ENV = os.environ
WORK = ENV['ISSUE24_WORK']
passed = failed = 0


def check(label, what, found):
    """found: None when the check holds, else what was found"""
    global passed, failed
    if found is None:
        passed += 1
        print('PASS %s: %s' % (label, what))
    else:
        failed += 1
        print('FAIL %s: %s [%s]' % (label, what, str(found).replace(WORK, 'WORK').replace('\n', ' ')[:300]))


def read(path):
    with open(path, errors='replace') as f:
        return f.read()


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(text)


# ------------------------------------------------------------------ known surfaces

def grow(lo, hi):
    """sizes with growing steps, like those of MakeNull"""
    v, step = [lo], 1
    while v[-1] + step < hi:
        v.append(v[-1] + step)
        step += 1
    return v + [hi]


E, G = grow(2, 40), grow(2, 60)  # numbers of experiments (rows) and genes (columns)
ALL_E, ALL_G = range(2, 41), range(2, 61)

BEND = lambda e, g: math.exp(-e / 25.0) + 0.6 * math.exp(-g / 35.0)  # 0.27 to 1.5, falls with both sizes
MEDIAN = lambda e, g: 0.45 + 0.15 * BEND(e, g)
SPREAD = lambda e, g: 0.02 + 0.10 * BEND(e, g)
SIGNED = lambda e, g: 0.12 * BEND(e, g) - 0.10     # both signs, lowest at the largest sizes
RISING = lambda e, g: 0.06 - 0.12 * BEND(e, g)     # both signs, lowest at the smallest sizes
ABOVE = lambda e, g: 1.30 + 0.30 * BEND(e, g)      # above 1 everywhere
BOTH = lambda e, g: 1.30 * BEND(e, g) - 0.60       # below 0 and above 1
STEEP = lambda e, g: 0.30 * math.exp(-(e + g) / 5.0) + 1e-9 * math.exp(-(e + g) / 60.0)  # a scale that falls to nearly 0


def table(f, e=E, g=G):
    """a table over both sizes as InterPolateNulls writes it"""
    return '\t' + '\t'.join(map(str, g)) + '\n' + ''.join('%d\t%s\n' % (x, '\t'.join(repr(f(x, y)) for y in g)) for x in e)


def vector(f, g=G):
    """a table over the gene sizes: a row of sizes after an empty cell, and a row of values"""
    return '\t' + '\t'.join(map(str, g)) + '\n' + '\t'.join(repr(f(40, y)) for y in g) + '\n'


def numbers(path):
    return [[float(x) for x in l.split('\t')] for l in read(path).splitlines()]


def off(path, f, one=False, part=0.02):
    """None when every smoothed value lies within a part of the range of its surface, else the worst"""
    if not os.path.isfile(path):
        return 'no ' + os.path.basename(path)
    got = numbers(path)
    want = [[f(40, g)] for g in ALL_G] if one else [[f(e, g) for g in ALL_G] for e in ALL_E]
    if len(got) != len(want) or any(len(a) != len(b) for a, b in zip(got, want)):
        return '%s has another size' % os.path.basename(path)
    flat = [x for r in want for x in r]
    worst = max(abs(a - b) if a == a else math.inf for r, s in zip(got, want) for a, b in zip(r, s))
    limit = part * (max(flat) - min(flat))
    return None if worst <= limit else '%s is off by up to %.3g, the limit is %.3g; smoothed %.4g to %.4g, right %.4g to %.4g' % (
        os.path.basename(path), worst, limit, min(map(min, got)), max(map(max, got)), min(flat), max(flat))


# ------------------------------------------------------------------ the smoothing in R

PREFIX = 'fx_nulls_'


class Smoothing:
    """One R session as level 5 of MAKflow starts it. tables: name without prefix and ending -> text."""

    def __init__(self, name, tables, pseudo=True, log=False, miner=None, vectors=True):
        self.dir = os.path.join(WORK, 'smooth', name)
        self.tables, self.name = tables, name
        for n, text in tables.items():
            write(os.path.join(self.dir, PREFIX + n + '_raw.txt'), text)
        t = lambda b: 'T' if b else 'F'
        script = 'library("fields")\nset.seed(759820)\nsource("%s")\nsetwd("%s")\nsessionInfo()\n' % (miner or ENV['ISSUE24_MINER'], self.dir)
        if vectors:
            script += 'tpsSmooth1D("%s",2,60, usePseudo=%s)\n' % (PREFIX, t(pseudo))
        script += 'tpsSmooth("%s",2,40,2,60,usePseudo=%s, useLog=%s)' % (PREFIX, t(pseudo), t(log))
        write(self.dir + '.R', script)
        with open(self.dir + '.R') as i, open(self.dir + '.out', 'w') as o:
            self.exit = subprocess.run([ENV['ISSUE24_R'], '--vanilla'], stdin=i, stdout=o, stderr=subprocess.STDOUT, timeout=300).returncode
        self.log = read(self.dir + '.out')

    def full(self, n):
        return os.path.join(self.dir, PREFIX + n + '_full.txt')

    def written(self):
        return sorted(f for f in os.listdir(self.dir) if f.endswith('full.txt'))

    def ending(self):
        errors = [l for l in self.log.splitlines() if l.startswith('Error') or l.startswith('NOT SMOOTHED')]
        return 'exit %d, %d smoothed tables, %s' % (self.exit, len(self.written()), ' / '.join(errors) or 'no error')

    def good(self, surfaces, part=0.02):
        """None when R ended with status 0 and every table lies on its surface"""
        if self.exit != 0:
            return self.ending()
        wrong = [w for w in (off(self.full(n), f, n.startswith(('FEAT', 'MAXTF', 'INTER')), part) for n, f in surfaces.items()) if w]
        return '; '.join(wrong) or None

    def stopped(self, names, *words):
        """None when R ended with another status, the last error names the tables and no others, the words are
        there, and no smoothed table is left"""
        if self.exit == 0 or self.written():
            return self.ending()
        error = self.log[self.log.rfind('\nError'):]
        named = [n for n in self.tables if PREFIX + n + '_raw.txt' in error]
        if sorted(named) != sorted(names):
            return 'the error names %s: %s' % (named, self.ending())
        missing = [w for w in words if w not in self.log]
        return 'not said: %s; %s' % (missing, self.ending()) if missing else None

    def as_reference(self, other, names=None):
        """None when this and the other run ended with status 0 and wrote the same bytes"""
        if self.exit or other.exit:
            return '%s; reference: %s' % (self.ending(), other.ending())
        names = names or list(self.tables)
        d = [n for n in names if not os.path.isfile(self.full(n)) or not os.path.isfile(other.full(n)) or read(self.full(n)) != read(other.full(n))]
        return 'other bytes: %s' % d if d else None


def smoothing():
    print('== 1. tpsSmooth and tpsSmooth1D on tables with known answers ==')
    jobs, pool = {}, ThreadPoolExecutor(int(ENV.get('ISSUE24_JOBS', '6')))

    def job(name, tables, **more):
        jobs[name] = pool.submit(Smoothing, name, tables, **more)

    def pairs(**medians):
        """the median tables given, each with a good 0.5IQR table"""
        s = {}
        for c, f in medians.items():
            s[c + '_median'], s[c + '_0.5IQR'] = f, SPREAD
        return s

    text = lambda surfaces: {n: (vector if n.startswith(('FEAT', 'MAXTF', 'INTER')) else table)(f) for n, f in surfaces.items()}
    places = {'first': 'BINARYC', 'middle': 'KENDALL', 'last': 'SPEARMAN'}  # in the order in which R lists the files
    kinds = {'negative': SIGNED, 'above-1': ABOVE, 'negative-and-above-1': BOTH}
    cases = {}
    for kind, f in kinds.items():
        for place, crit in places.items():
            m = {c: MEDIAN for c in places.values()}
            m[crit] = f
            cases['%s %s' % (kind, place)] = pairs(**m)
    # the same surface under names that sort before and after the good ones, two bad ones around a good one
    cases['negative and above-1, in this order'] = pairs(BINARYC=SIGNED, KENDALL=ABOVE, SPEARMAN=MEDIAN)
    cases['above-1 and negative, in this order'] = pairs(BINARYC=ABOVE, KENDALL=SIGNED, SPEARMAN=MEDIAN)
    cases['vectors, one above 1'] = {'FEAT_median': MEDIAN, 'FEAT_0.5IQR': SPREAD, 'MAXTF_median': ABOVE, 'MAXTF_0.5IQR': SPREAD, 'MSER_median': MEDIAN, 'MSER_0.5IQR': SPREAD}
    signed = {'FEAT_median': SIGNED, 'FEAT_0.5IQR': SPREAD, 'MAXTF_median': MEDIAN, 'MAXTF_0.5IQR': SPREAD, 'MSER_median': MEDIAN, 'MSER_0.5IQR': SPREAD}
    job('vector-negative', text(signed))
    for n, s in cases.items():
        job(n.replace(' ', '-').replace(',', ''), text(s))

    clean = dict(pairs(MSER=MEDIAN, FEMR=lambda e, g: 0.1 + 0.2 * BEND(e, g)), **{'FEAT_median': MEDIAN, 'FEAT_0.5IQR': SPREAD, 'MAXTF_median': MEDIAN, 'MAXTF_0.5IQR': SPREAD})
    four = [(p, l) for p in (True, False) for l in (True, False)]
    setting = lambda p, l: 'pseudo-%s-log-%s' % ('ny'[p], 'ny'[l])
    for p, l in four:
        job('clean-' + setting(p, l), text(clean), pseudo=p, log=l)
        job('clean-%s-reference' % setting(p, l), text(clean), pseudo=p, log=l, miner=ENV['ISSUE24_REF_MINER'])
    alone = {'MEAN_median': RISING}
    job('negative-alone', text(alone))
    job('negative-alone-reference', text(alone), miner=ENV['ISSUE24_REF_MINER'])
    job('signed-in-log', text(pairs(MEAN=SIGNED, MSER=MEDIAN)), log=True)

    good = text(dict(pairs(FEMR=MEDIAN, MSER=MEDIAN), **{'FEAT_median': MEDIAN, 'FEAT_0.5IQR': SPREAD}))
    lines = good['MSER_median'].splitlines(True)

    def cell(value, row=4, col=5):
        c = lines[row].rstrip('\n').split('\t')
        c[col] = value
        return ''.join(lines[:row]) + '\t'.join(c) + '\n' + ''.join(lines[row + 1:])

    zero, zeros = lambda e, g: 0.0, 'every value is zero'
    bad = {'zeros first': ({'BINARYC_median': table(zero)}, [zeros]),
           'zeros last': ({'SPEARMAN_0.5IQR': table(zero)}, [zeros]),
           'zeros in a vector': ({'FEAT_0.5IQR': vector(zero)}, [zeros]),
           'NaN': ({'MSER_median': cell('NaN')}, ['1 of its %d values are not finite numbers' % (len(E) * len(G))]),
           'NA': ({'MSER_median': cell('NA')}, ['1 of its']),
           'Inf': ({'MSER_median': cell('Inf')}, ['1 of its']),
           'null': ({'MSER_median': cell('null')}, ['holds a value that is not a number']),
           'an empty cell': ({'MSER_median': cell('')}, ['1 of its']),
           'NaN in a vector': ({'FEAT_median': good['FEAT_median'].replace(repr(MEDIAN(40, G[3])), 'NaN')}, ['1 of its %d values' % len(G)]),
           'a short row': ({'MSER_median': ''.join(lines[:4]) + lines[4].rsplit('\t', 3)[0] + '\n' + ''.join(lines[5:])}, ['cannot be read']),
           'an empty file': ({'MSER_median': ''}, ['cannot be read']),
           'one negative number everywhere': ({'MSER_median': table(lambda e, g: -0.25)}, ['the same negative number']),
           'too few sizes to fit': ({'MSER_median': table(MEDIAN, E[:1], G[:2])}, ['the fit failed']),
           'four kinds at once': ({'BINARYC_median': table(zero), 'FEAT_median': vector(zero), 'MSER_median': cell('NaN'), 'SPEARMAN_0.5IQR': ''}, [zeros, 'cannot be read', '1 of its'])}
    for n, (t, _) in bad.items():
        job('stop-' + n.replace(' ', '-'), dict(good, **t))
    job('stop-zeros-without-pseudo', dict(good, MSER_median=table(zero)), pseudo=False)
    some = lambda e, g: 0.0 if (e, g) == (E[2], G[3]) else MEDIAN(e, g)
    job('stop-a-zero-in-log-without-pseudo', dict(good, MSER_median=table(some)), pseudo=False, log=True)

    steep = dict(good, **{'MSER_0.5IQR': table(STEEP)})
    job('stop-scale-below-zero', steep)
    job('scale-in-log', steep, log=True)
    job('stop-scale-negative-in-log', dict(good, **{'MSER_0.5IQR': table(SIGNED)}), log=True)
    job('many-tables', {('C%02d_median' % i): table(zero) for i in range(60)})
    # called as the older variants of MAKflow call it for a run without TF, feature or interaction data
    job('without-vectors', {n: t for n, t in steep.items() if 'FEAT' not in n}, vectors=False)
    pool.shutdown()
    r = {n: j.result() for n, j in jobs.items()}

    for n, s in cases.items():
        q = r[n.replace(' ', '-').replace(',', '')]
        check('smooth ' + n, 'status 0, and each of the %d smoothed tables is within 2 percent of the range of its surface' % len(s), q.good(s))
    for p, l in four:
        c = 'clean, pseudo %s, log %s' % ('ny'[p], 'ny'[l])
        check('smooth ' + c, 'status 0 and the 8 smoothed tables, 4 over both sizes and 4 vectors, have the bytes of master', r['clean-' + setting(p, l)].as_reference(r['clean-%s-reference' % setting(p, l)]))
        check('smooth ' + c, 'they lie within 2 percent of their surfaces', r['clean-' + setting(p, l)].good(clean))
    check('smooth negative-alone', 'a negative table by itself that did not start the second fit has the bytes of master', r['negative-alone'].as_reference(r['negative-alone-reference']))
    check('smooth negative-alone', 'it lies within 2 percent of its surface', r['negative-alone'].good(alone))
    # In log the shifted table has one cell at the pseudocount, a thousandth of the next: the fit is bent around it, on master too.
    q = r['vector-negative']
    check('smooth a negative vector', 'it is shifted back: within 60 percent of the range of its surface, where master is off by more than the whole range', q.good({'FEAT_median': SIGNED}, 0.6))
    check('smooth a negative vector', 'the tables beside it lie within 2 percent of their surfaces', q.good({n: f for n, f in signed.items() if n != 'FEAT_median'}))
    check('smooth signed-in-log', 'a negative table over both sizes in log lies within 20 percent of the range of its surface', r['signed-in-log'].good({'MEAN_median': SIGNED}, 0.2))
    check('smooth signed-in-log', 'the tables after a negative one lie within 2 percent of their surfaces with log on too', r['signed-in-log'].good({'MEAN_0.5IQR': SPREAD, 'MSER_median': MEDIAN, 'MSER_0.5IQR': SPREAD}))
    for n, (t, words) in bad.items():
        check('smooth ' + n, 'R ends with an error that names %s and no other table, says why, and leaves no smoothed table' % ', '.join(sorted(t)), r['stop-' + n.replace(' ', '-')].stopped(list(t), *words))
    check('smooth zeros without pseudo', 'the same without a pseudocount, where the fit itself would run', r['stop-zeros-without-pseudo'].stopped(['MSER_median'], zeros))
    check('smooth a zero in log without pseudo', 'the error names the table, and the message names the setting pseudo', r['stop-a-zero-in-log-without-pseudo'].stopped(['MSER_median'], 'the setting "pseudo" of the MAKflow parameter file'))
    check('smooth a scale at or below zero', 'without log the error names the 0.5IQR table and the setting log, and leaves no smoothed table, not of the vectors either', r['stop-scale-below-zero'].stopped(['MSER_0.5IQR'], 'smoothed values are at or below zero', 'Set log = y in the MAKflow parameter file'))
    check('smooth a scale at or below zero', 'the same when only tpsSmooth is called', r['without-vectors'].stopped(['MSER_0.5IQR'], 'Set log = y'))
    q = r['scale-in-log']
    check('smooth a scale at or below zero', 'with log it is taken, and every value is above zero and within 2 percent of the range of its surface', q.good({'MSER_0.5IQR': STEEP, 'MSER_median': MEDIAN}) or (None if min(map(min, numbers(q.full('MSER_0.5IQR')))) > 0 else 'a value at or below zero'))
    q = r['stop-scale-negative-in-log']
    check('smooth a negative scale', 'a 0.5IQR table with negative averages is refused with log on, and the setting log is not offered', q.stopped(['MSER_0.5IQR'], 'its averaged table holds a negative value') or ('log is offered' if 'Set log' in q.log else None))
    check('smooth 60 bad tables', 'the error names all of them', r['many-tables'].stopped(list(r['many-tables'].tables), zeros))
    for n in sorted(r):
        print('OBSERVED smooth %s: %s' % (n, r[n].ending().replace(WORK, 'WORK')[:260]))


if __name__ == '__main__':
    smoothing()
    print('ISSUE24 TOTAL pass=%d fail=%d' % (passed, failed))
    sys.exit(1 if failed else 0)
