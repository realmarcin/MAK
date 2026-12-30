#!/usr/bin/env python3
"""Date: 2026-12-30
Issues: realmarcin/MAK #24 (first part: the smoothing of the averaged null tables) and #163 (level 5 leaves
    smoothed tables of an earlier run beside the new ones), with the status of the smoothing from #137.
Purpose: test one Miner.R and one MAK jar.
    1. tpsSmooth1D and tpsSmooth in R, called as MAKflow calls them, on tables sampled from known surfaces;
       every smoothed value is compared with its surface.
    2. MAKflow, levels 4 and 5, with null tasks made by MakeNull and the real smoothing. Where a case needs a
       smoothing that goes wrong in a given way, a script stands in for R.
    3. check_smoothed_tables.py on what master's Miner.R and the one under test wrote.
Usage: started by issue24_run_tests.sh, which sets the environment below.
Input: ISSUE24_* environment variables: WORK, MINER, REF_MINER (Miner.R of master), JAR, REF_JAR (of master), JRI
    (directory of JRI.jar), JAVA_BIN, R (the program), FIXTURES (the expression data as the runner makes them),
    FIXTURE11 (feature data); and R_LIBS.
Output: one directory for each case under WORK; one PASS or FAIL line for each check and a total on standard output.
    Exit 0 if all checks pass, 1 if one does not."""
import math, os, random, shutil, signal, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

ENV = os.environ
WORK = ENV['ISSUE24_WORK']
CHECKER = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_smoothed_tables.py')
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


results = {}  # the sessions of part 1 by name, for part 3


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
        job(n.replace(' ', '-').replace(',', '') + '-reference', text(s), miner=ENV['ISSUE24_REF_MINER'])
    dice = random.Random(24)
    job('noise-reference', {'MSER_median': table(lambda e, g: MEDIAN(e, g) * dice.lognormvariate(0, 0.2)), 'MSER_0.5IQR': table(lambda e, g: 0.2 * dice.lognormvariate(0, 0.5)),
                            'FEAT_median': vector(lambda e, g: 0.4 * dice.lognormvariate(0, 0.2))}, miner=ENV['ISSUE24_REF_MINER'])
    job('vector-negative-reference', text({'FEAT_median': SIGNED, 'FEAT_0.5IQR': SPREAD}), miner=ENV['ISSUE24_REF_MINER'])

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
    results.update(r)
    results['cases'] = {n.replace(' ', '-').replace(',', ''): s for n, s in cases.items()}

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
    # one session in two directories: the second stops, and the tables of the first are none of its business
    two = os.path.join(WORK, 'smooth', 'two-directories')
    for d, t in (('good', good['MSER_median']), ('bad', table(zero))):
        write(os.path.join(two, d, PREFIX + 'MSER_median_raw.txt'), t)
    script = 'library(fields); source("%s"); for (d in c("good", "bad")) { setwd(file.path("%s", d)); tpsSmooth("%s",2,40,2,60,TRUE,FALSE) }' % (ENV['ISSUE24_MINER'], two, PREFIX)
    q = subprocess.run([ENV['ISSUE24_R'], '--vanilla', '--slave'], input=script, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    left = [d for d in ('good', 'bad') if os.path.exists(os.path.join(two, d, PREFIX + 'MSER_median_full.txt'))]
    check('smooth two directories', 'a stop in one directory leaves the smoothed table that the session wrote in another', None if q.returncode and left == ['good'] else 'exit %d, smoothed in %s' % (q.returncode, left))
    for n in sorted(r):
        print('OBSERVED smooth %s: %s' % (n, r[n].ending().replace(WORK, 'WORK')[:260]))


# ------------------------------------------------------------------ MAKflow, levels 4 and 5

FLOW = 'expr_main_nulls_abs000_g3_6_e3_6_n4_'
THREE, ONE = ['MSER', 'FEMR', 'FEAT'], ['MSER']
KINDS = ['0.5IQR', 'median']


def names(crits, ending='full'):
    return sorted('%s%s_%s_%s.txt' % (FLOW, c, k, ending) for c in crits for k in KINDS)


def tree(d):
    """the files under a directory with their bytes"""
    found = {}
    for r, ds, fs in os.walk(d):
        for f in fs:
            p = os.path.join(r, f)
            with open(p, 'rb') as h:
                found[os.path.relpath(p, d)] = h.read()
    return found


def java(jar, main, args, cwd, log, path=None):
    env = dict(ENV, CLASSPATH=jar + ':' + ENV['ISSUE24_JRI'] + '/JRI.jar', PATH='%s:%s/usr/bin:/bin' % (ENV['ISSUE24_JAVA_BIN'], path + ':' if path else ''))
    with open(log, 'w') as o:
        p = subprocess.Popen([ENV['ISSUE24_JAVA_BIN'] + '/java', '--enable-native-access=ALL-UNNAMED', '-Djava.library.path=' + ENV['ISSUE24_JRI'], '-Xmx1G', main] + args,
                             cwd=cwd, env=env, stdin=subprocess.DEVNULL, stdout=o, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            code = p.wait(timeout=120)  # a run takes a few seconds
        except subprocess.TimeoutExpired:
            code = 'none: it still ran after 120 s'
            os.killpg(p.pid, signal.SIGKILL)  # with the shell and the R it started
            p.wait()
    return code, read(log)


def null_tasks(name, crits, seeds=(1, 2, 3)):
    """null tasks, as level 3 of MAKflow starts them"""
    d, fx = os.path.join(WORK, 'flow', name), ENV['ISSUE24_FIXTURES']
    os.makedirs(d)
    for seed in seeds:
        a = ['-source', ENV['ISSUE24_REF_MINER'], '-intxt', fx + '/expr_main.txt', '-inR', fx + '/expr_main.Rdata', '-out', '%s/files_of_interest/%s_%d' % (d, FLOW, seed),
             '-gmin', '3', '-gmax', '6', '-emin', '3', '-emax', '6', '-nsamp', '4', '-genes', fx + '/expr_main_geneids.txt', '-seed', str(seed), '-crits', crits, '-frxnsign', 'F', '-abs', '0,0,0', '-debug', 'n']
        if 'feat' in crits.lower():
            a += ['-infeat', ENV['ISSUE24_FIXTURE11'] + '/feat_main.txt']
        code, out = java(ENV['ISSUE24_REF_JAR'], 'DataMining.MakeNull', a, d, '%s/task-%d.log' % (d, seed))
        if code:
            raise SystemExit('null task %d of %s: exit %s, %s' % (seed, name, code, out[-300:]))
    return d


def stand_in(name, script):
    """a directory with a script in the place of R. It starts in the directory of the averaged tables."""
    d = os.path.join(WORK, 'flow', 'stand-ins', name)
    write(d + '/R', '#!/bin/bash\ncd "$(sed -n \'s/^setwd("\\(.*\\)")$/\\1/p\')" || exit 99\nsmooth() { cp "$1" "${1%%raw.txt}full.txt"; }\n%s\n' % script)
    os.chmod(d + '/R', 0o755)
    return d


class Flow:
    """A workspace as levels 1 to 3 leave it."""

    def __init__(self, name, tasks):
        self.name, self.dir, self.runs = name, os.path.join(WORK, 'flow', name), 0
        os.makedirs(self.dir + '/level1.1')
        for f in ('expr_main.Rdata', 'expr_main_geneids.txt', 'expr_main_expids.txt'):
            shutil.copy(os.path.join(ENV['ISSUE24_FIXTURES'], f), self.dir + '/level1.1')
        shutil.copy(ENV['ISSUE24_FIXTURES'] + '/expr_main.txt', self.dir)
        for d in ('files_of_interest', 'files_of_interest_out'):
            shutil.copytree(os.path.join(tasks, d), os.path.join(self.dir, 'level2.1', d))

    def run(self, start=4, crit='MSER_FEMR_feat', jar=None, miner=None, stdout=True, log=False, r=None, jobs=3):
        self.runs += 1
        base = '%s-run-%d' % (self.dir, self.runs)
        write(base + '.parameters', 'R = %s\nstart = %d\nstop = 5\ndata = expr_main.txt\ncrit = %s\n%slocalpath = %s/\nworkspace = %s\nabs = 0,0,0\nimin = 3\nimax = 6\njmin = 3\njmax = 6\nnsamp = 4\nmaxnulljobs = %d\nlog = %s\n' % (
            miner or ENV['ISSUE24_MINER'], start, crit, 'feat = %s/feat_main.txt\n' % ENV['ISSUE24_FIXTURE11'] if 'feat' in crit.lower() else '', os.path.dirname(self.dir), self.name, jobs, 'ny'[log]))
        self.exit, self.out = java(jar or ENV['ISSUE24_JAR'], 'DataMining.MAKflow', ['-parameters', base + '.parameters'] + ([] if stdout else ['-stdout', 'n']), self.dir, base + '.log',
                                   os.path.dirname(ENV['ISSUE24_R']) if r is None else r)
        print('OBSERVED flow %s, run %d: %s; smoothed tables in level5.1: %d, in level4.1: %d' % (self.name, self.runs, self.ending().replace(WORK, 'WORK').replace(FLOW, 'PREFIX')[:700], len(self.full()), len(self.full(4))))
        return self

    def at(self, *path):
        return os.path.join(self.dir, *path)

    def full(self, level=5, ending='full.txt'):
        d = self.at('level%d.1' % level)
        return sorted(f for f in os.listdir(d) if f.endswith(ending)) if os.path.isdir(d) and os.access(d, os.R_OK) else []

    def error(self):
        return ' AND '.join(l for l in self.out.splitlines() if l.startswith('ERROR: ') and 'account and/or partition' not in l)

    def ending(self):
        return 'exit %s, %s%s' % (self.exit, ', '.join(l.split(':')[0] for l in self.out.splitlines() if l.startswith('LEVEL ')), ', ' + self.error() if self.error() else '')

    def completed(self, crits, want=None):
        """None when the run ended well, level5.1 holds the smoothed tables of these criteria and no other, with
        the wanted bytes, and none is left in level4.1"""
        if self.exit or '\nLEVEL 5 COMPLETED' not in self.out:
            return self.ending()
        if self.full() != names(crits):
            return 'level5.1 holds %s' % self.full()
        if self.full(4):
            return 'level4.1 holds %s' % self.full(4)
        if want is None:
            return None
        got = tree(self.at('level5.1'))
        return next(('%s has other bytes' % n for n in names(crits) if got[n] != want[n]), None)

    def stopped(self, *words):
        """None when level 5 ended with status 1 and an ERROR line with these words, without an exception, and no
        smoothed table is in level5.1"""
        if self.exit != 1 or 'LEVEL 5 COMPLETED' in self.out or 'Exception in thread' in self.out:
            return self.ending()
        missing = [w for w in words if w not in self.error()]
        if missing:
            return 'not said: %s; %s' % (missing, self.error())
        return 'level5.1 holds %s' % self.full() if self.full() else None

    def holds(self, where, want):
        """None when a directory holds these files, name -> bytes, and nothing else"""
        got = tree(self.at(where)) if os.path.isdir(self.at(where)) else None
        return 'no ' + where if got is None else None if got == want else '%s holds %s' % (where, sorted(got)) if sorted(got) != sorted(want) else where + ': other bytes'


def flow():
    print('== 2. MAKflow, levels 4 and 5 ==')
    tasks, mean = null_tasks('tasks', 'MSER_FEMR_feat'), null_tasks('tasks-mean', 'MEDRMEAN', (1,))
    ref = Flow('reference', tasks).run(jar=ENV['ISSUE24_REF_JAR'], miner=ENV['ISSUE24_REF_MINER'])
    want = {n: b for n, b in tree(ref.at('level5.1')).items() if n.endswith('full.txt')}
    if ref.exit or sorted(want) != names(THREE):
        raise SystemExit('the reference run: ' + ref.ending())
    marked = lambda text: {n: ('%s %s\n' % (text, n)).encode() for n in names(THREE)}
    everything = stand_in('everything', 'for f in *raw.txt; do smooth "$f"; done')

    def put(f, level, files):
        os.makedirs(f.at('level%d.1' % level), exist_ok=True)
        for n, b in files.items():
            with open(f.at('level%d.1' % level, n), 'wb') as h:
                h.write(b)

    f = Flow('normal', tasks).run()
    check('flow normal', 'levels 4 and 5 complete, level5.1 holds the six smoothed tables with the bytes of master, and nothing is set aside', f.completed(THREE, want) or ('SET ASIDE' if 'SET ASIDE' in f.out else None))
    f = Flow('stdout-off', tasks).run(stdout=False)
    check('flow stdout off', 'the same with standard output off, and the output of R is in level5.0/Rsmooth_shell.sh.out', f.completed(THREE, want) or (None if os.path.isfile(f.at('level5.0/Rsmooth_shell.sh.out')) and 'wrote' in read(f.at('level5.0/Rsmooth_shell.sh.out')) else 'no output of R'))
    Flow('mean-reference', mean).run(crit='MEDRMEAN', jobs=1, jar=ENV['ISSUE24_REF_JAR'], miner=ENV['ISSUE24_REF_MINER'])
    f = Flow('mean', mean).run(crit='MEDRMEAN', jobs=1)
    log = f.at('level5.1/expr_main_smooth.R.out')
    inside = lambda n: (lambda a, s: min(a) - 0.1 * (max(a) - min(a)) <= min(s) and max(s) - min(s) > 0.2 * (max(a) - min(a)))(
        [float(x) for l in read(f.at('level4.1', n + '_raw.txt')).splitlines()[1:] for x in l.split('\t')[1:]], [x for r in numbers(f.at('level5.1', n + '_full.txt')) for x in r])
    check('flow mean', 'one null task of MEDRMEAN, whose 0.5IQR reaches 1.7: the run completes, and the smoothed table follows the averaged one instead of being flat', f.completed(['MEDRMEAN']) or (None if inside(FLOW + 'MEDRMEAN_0.5IQR') else 'it is flat; the second fit was used %d times' % read(log).count('pseudocount2')))

    # the smoothing fails
    f = Flow('zeros', tasks).run()
    old = {n: b for n, b in tree(f.at('level5.1')).items() if n.endswith('full.txt')}
    bad = FLOW + 'FEMR_0.5IQR_raw.txt'
    write(f.at('level4.1', bad), '\t3\t4\t6\n3\t0.0\t0.0\t0.0\n4\t0.0\t0.0\t0.0\n6\t0.0\t0.0\t0.0\n')
    f.run(start=5)
    check('flow a table of zeros', 'level 5 ends with status 1 and names its log, which names the table; no smoothed table is in level5.1 or level4.1', f.stopped('ended with status 1 ', f.at('level5.1/expr_main_smooth.R.out')) or (
        None if bad + ': every value is zero' in read(f.at('level5.1/expr_main_smooth.R.out')) and not f.full(4) else 'the log does not name it, or level4.1 holds %s' % f.full(4)))
    check('flow a table of zeros', 'the smoothed tables of the earlier run are in level5.1/set_aside_1, byte for byte', f.holds('level5.1/set_aside_1', old))
    f = Flow('scale', tasks).run()
    steep = lambda e, g: 0.3 * math.exp(-4.0 * (e - 3 + g - 3)) + 1e-9
    write(f.at('level4.1', FLOW + 'MSER_0.5IQR_raw.txt'), table(steep, [3, 4, 5, 6], [3, 4, 5, 6]))
    f.run(start=5)
    check('flow a scale at or below zero', 'level 5 ends with status 1, and the log names the table and the setting log', f.stopped('ended with status 1 ') or (None if all(w in read(f.at('level5.1/expr_main_smooth.R.out')) for w in ('MSER_0.5IQR_raw.txt: ', 'Set log = y in the MAKflow parameter file')) else 'the log does not say it'))
    f.run(start=5, log=True)
    check('flow a scale at or below zero', 'with log = y in the parameter file the same tables are smoothed, and the scale is above zero', f.completed(THREE) or (None if min(map(min, numbers(f.at('level5.1', FLOW + 'MSER_0.5IQR_full.txt')))) > 0 else 'a value at or below zero'))
    f = Flow('no-R', tasks).run(r='')
    check('flow without R', 'level 5 ends with status 1 and says that the smoothing ended with status 127', f.stopped('ended with status 127 '))
    f = Flow('fails-stdout-off', tasks).run(stdout=False, r=stand_in('fails', 'echo a reason; exit 3'))
    check('flow a smoothing that fails with standard output off', 'level 5 ends with status 1 and names the file that holds the output of R', f.stopped('ended with status 3 ', 'The output of R is in ' + f.at('level5.0/Rsmooth_shell.sh.out')) or (None if 'a reason' in read(f.at('level5.0/Rsmooth_shell.sh.out')) else 'the output is not there'))
    f = Flow('much-output', tasks).run(stdout=False, r=stand_in('much-output', 'for i in $(seq 1 4000); do echo "line $i of a long output, longer than a pipe holds ........................"; done; for f in *raw.txt; do smooth "$f"; done'))
    check('flow much output', 'a smoothing that prints 300 kB with standard output off ends, and the level completes', f.completed(THREE))
    f = Flow('cut-off', tasks).run(r=stand_in('cut-off', 'for f in *FEMR*raw.txt; do smooth "$f"; done; kill -9 $$'))
    half = tree(f.at('level4.1'))
    check('flow a smoothing that is cut off', 'R is killed after two tables: level 5 ends with status 1 and moves nothing to level5.1', f.stopped('ended with status 137 '))
    f.run(start=5)
    check('flow a smoothing that is cut off', 'the next level 5 completes, and the two tables that were left in level4.1 are in level4.1/set_aside_1', f.completed(THREE, want) or f.holds('level4.1/set_aside_1', {n: half[n] for n in half if n.endswith('full.txt')}))

    # status 0, but a smoothed table is missing
    one = FLOW + 'FEAT_median_full.txt'
    for n, script, words in (('missing', 'rm %s' % one, 'does not hold ' + one), ('empty', ': > %s' % one, 'or as something that is not a file, ' + one), ('a directory', 'rm %s; mkdir %s' % (one, one), 'or as something that is not a file, ' + one)):
        f = Flow(('one-' + n).replace(' ', '-'), tasks).run(r=stand_in(('one-' + n).replace(' ', '-'), 'for f in *raw.txt; do smooth "$f"; done; ' + script))
        check('flow one smoothed table is %s' % n, 'the smoothing ends with status 0; level 5 ends with status 1, names that table and no other, and moves nothing', f.stopped('ended with status 0, but', words) or ('another is named' if f.error().count('_full.txt') != 1 else None))
    f = Flow('move-fails', tasks)
    f.run(r=stand_in('move-fails', 'for f in *raw.txt; do smooth "$f"; done; chmod a-w ../level5.1'))
    os.chmod(f.at('level5.1'), 0o755)
    check('flow the move fails', 'level5.1 cannot be written after the smoothing: level 5 ends with status 1 and names the output of mv', f.stopped('mv ended with status 1', f.at('level5.0/mv.sh.out')))

    # the log cannot be opened
    for n, target in (('directory', 'level5.1'), ('log', 'level5.1/expr_main_smooth.R.out')):
        f = Flow('closed-' + n, tasks)
        os.makedirs(f.at('level5.1'))
        write(f.at('level5.1/expr_main_smooth.R.out'), 'an earlier log\n')
        if n == 'directory':
            os.remove(f.at('level5.1/expr_main_smooth.R.out'))
        os.chmod(f.at(target), 0o555)
        f.run()
        os.chmod(f.at(target), 0o755)
        check('flow the %s cannot be written' % n, 'level 5 ends with status 1 before the smoothing is started, and says where the smoothed tables could not be written, which log could not be opened and why',
              f.stopped('The smoothing was not started and the smoothed tables could not be written to ' + f.at('level5.1/'), f.at('level5.1/expr_main_smooth.R.out') + ' cannot be opened for writing: ', '(Permission denied)')
              or ('it was started' if os.path.exists(f.at('level5.0/Rsmooth_shell.sh')) else None) or (None if n == 'directory' or read(f.at(target)) == 'an earlier log\n' else 'the log was changed'))

    # smoothed tables of an earlier run
    f = Flow('narrower', tasks).run()
    before = {n: b for n, b in tree(f.at('level5.1')).items() if n.endswith('full.txt')}
    f.run(crit='MSER')
    check('flow a narrower run', 'after a run of three criteria one of MSER alone leaves only its two tables in level5.1, with the bytes of master', f.completed(ONE, want))
    check('flow a narrower run', 'the six of before are in level5.1/set_aside_1, byte for byte, and standard output says so once', f.holds('level5.1/set_aside_1', before) or (None if f.out.count('SET ASIDE: the smoothed tables') == 1 and f.at('level5.1/set_aside_1/') in f.out else 'it is not said'))
    f = Flow('left-in-both', tasks).run()
    put(f, 5, marked('left in level5.1'))
    put(f, 4, marked('left in level4.1'))
    f.run(start=5)
    check('flow older tables in both directories', 'level 5 smooths anew, and each older table is in the set_aside_1 of its own directory', f.completed(THREE, want) or f.holds('level5.1/set_aside_1', marked('left in level5.1')) or f.holds('level4.1/set_aside_1', marked('left in level4.1')))
    f = Flow('three-runs', tasks)
    kept, ok = [], None
    for i, (crit, crits) in enumerate((('MSER_FEMR_feat', THREE), ('MSER', ONE), ('MSER_FEMR_feat', THREE))):
        f.run(crit=crit)
        ok = ok or f.completed(crits, want)
        put(f, 5, {n: ('run %d %s' % (i, n)).encode() for n in names(crits)})  # so that the runs can be told apart
        kept.append({n: ('run %d %s' % (i, n)).encode() for n in names(crits)})
    check('flow three runs', 'three runs of levels 4 and 5 one after another, the second narrower: each leaves its own smoothed tables in level5.1, with the bytes of master', ok)
    check('flow three runs', 'the smoothed tables of the first are in level5.1/set_aside_1 and those of the second in set_aside_2', f.holds('level5.1/set_aside_1', kept[0]) or f.holds('level5.1/set_aside_2', kept[1]))
    asides = [sorted(tree(f.at('level4.1', 'set_aside_%d' % i))) for i in (1, 2)]
    check('flow three runs', 'the averaged tables of the first two are in the set_aside directories of level4.1', None if asides == [names(THREE, 'raw'), names(ONE, 'raw')] else asides)
    f = Flow('stops-early', tasks).run()
    os.remove(f.at('level4.1', FLOW + 'FEMR_median_raw.txt'))
    f.run(start=5)
    check('flow an averaged table is missing', 'level 5 ends with status 1 as before, and the smoothed tables of the earlier run are set aside, so that level 7 cannot take them', f.stopped('does not hold ' + FLOW + 'FEMR_median_raw.txt') or f.holds('level5.1/set_aside_1', want))
    f = Flow('cannot-list', tasks).run()
    os.chmod(f.at('level5.1'), 0o333)
    f.run(start=5)
    os.chmod(f.at('level5.1'), 0o755)
    check('flow level5.1 cannot be listed', 'level 5 ends with status 1 and says so', None if f.exit == 1 and 'The directory of the smoothed null tables: %s cannot be listed' % f.at('level5.1/') in f.error() else f.ending())
    f = Flow('nonull', tasks)
    put(f, 5, marked('left'))
    f.run(crit='MSERnonull', r=everything)
    check('flow a criterion with nonull', 'level 5 smooths nothing and completes, and the tables in level5.1 are left alone', None if f.exit == 0 and 'LEVEL 5 COMPLETED' in f.out and f.holds('level5.1', marked('left')) is None else f.ending() + ', %s' % f.holds('level5.1', marked('left')))


# ------------------------------------------------------------------ the check for finished runs

def checked(*dirs):
    p = subprocess.run([sys.executable, CHECKER] + list(dirs), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return p.returncode, p.stdout


def verdicts(out):
    """smoothed table -> verdict"""
    v = {}
    for l in out.splitlines():
        w = l.split()
        f = [x for x in w if x.endswith('_full.txt')]
        if f and not l.startswith(('log ', 'NOTHING')):
            v[f[0]] = l[:l.index(f[0])].strip()
    return v


def checker():
    print('== 3. check_smoothed_tables.py ==')
    for n, s in results['cases'].items():
        q = results[n + '-reference']
        code, out = checked(q.dir)
        wrong = {PREFIX + t + '_full.txt' for t, f in s.items() if off(q.full(t), f, t.startswith(('FEAT', 'MAXTF')))}
        named = {t for t, v in verdicts(out).items() if v != 'ok'}
        check('checker ' + n, 'on what master wrote it names exactly the tables that lie off their surfaces', None if named == wrong and code == bool(wrong) else 'status %d, named %s, off %s' % (code, sorted(named), sorted(wrong)))
    q = results['negative-first-reference']
    v = verdicts(checked(q.dir)[1])
    check('checker negative-first', 'the negative table is a WRONG FIT and those after it are SHIFTED', None if v == {PREFIX + 'BINARYC_median_full.txt': 'WRONG FIT', PREFIX + 'BINARYC_0.5IQR_full.txt': 'ok', PREFIX + 'KENDALL_0.5IQR_full.txt': 'SHIFTED', PREFIX + 'KENDALL_median_full.txt': 'SHIFTED', PREFIX + 'SPEARMAN_0.5IQR_full.txt': 'SHIFTED', PREFIX + 'SPEARMAN_median_full.txt': 'SHIFTED'} else v)
    q = results['vector-negative-reference']
    v = verdicts(checked(q.dir)[1])
    check('checker a negative vector', 'a one-row table that was not shifted back is named', None if v == {PREFIX + 'FEAT_median_full.txt': 'NOT SHIFTED BACK', PREFIX + 'FEAT_0.5IQR_full.txt': 'ok'} else v)
    for n in ['noise-reference'] + ['clean-pseudo-%s-log-%s-reference' % (p, l) for p in 'ny' for l in 'ny']:
        code, out = checked(results[n].dir)
        check('checker ' + n, 'good tables of master, over both sizes and over one, are ok with status 0', None if code == 0 and set(verdicts(out).values()) == {'ok'} else 'status %d: %s' % (code, verdicts(out)))
    bad = {}
    for n, q in results.items():
        if n != 'cases' and not n.endswith('-reference') and q.written():
            bad.update({n + '/' + t: v for t, v in verdicts(checked(q.dir)[1]).items() if v != 'ok'})
    check('checker the Miner.R under test', 'every smoothed table that it wrote in part 1 is ok', bad or None)

    # a run directory with the layout of MAKflow
    def layout(name, source, aside=None):
        d = os.path.join(WORK, 'check', name)
        for level, ending in (('level4.1', '_raw.txt'), ('level5.1', '_full.txt')):
            os.makedirs(os.path.join(d, level))
            for f in sorted(os.listdir(source.dir)):
                if f.endswith(ending):
                    shutil.copy(os.path.join(source.dir, f), os.path.join(d, level))
            if aside:
                shutil.copytree(aside.dir, os.path.join(d, level, 'set_aside_1'))
        return d

    good, broken = results['clean-pseudo-y-log-n-reference'], results['negative-first-reference']
    d = layout('aside', good, broken)
    before = {p: (b, os.stat(os.path.join(d, p)).st_mtime_ns) for p, b in tree(d).items()}
    code, out = checked(d)
    check('checker set_aside', 'the damaged tables in the set_aside directories of level4.1 and level5.1 are not read: 8 smoothed, 8 averaged, status 0', None if code == 0 and '8 smoothed tables, 8 averaged tables: 0 damaged, 0 not compared' in out else 'status %d: %s' % (code, out[-200:]))
    check('checker reads only', 'the run directory is as it was, with the times of its files', None if before == {p: (b, os.stat(os.path.join(d, p)).st_mtime_ns) for p, b in tree(d).items()} else 'it changed')
    d = layout('no-averaged', good)
    shutil.rmtree(d + '/level4.1')
    code, out = checked(d)
    check('checker no averaged table', 'it says that nothing could be compared, and ends with status 2', None if code == 2 and 'NO AVERAGED TABLE was found' in out and set(verdicts(out).values()) == {'-'} else 'status %d: %s' % (code, out[-200:]))
    code, out = checked(d + '/level5.1/..', os.path.join(WORK, 'check', 'aside', 'level4.1'))
    check('checker two directories', 'the averaged tables can be given as a second directory', None if code == 0 else 'status %d: %s' % (code, out[-200:]))
    empty = os.path.join(WORK, 'check', 'empty')
    os.makedirs(empty)
    code, out = checked(empty)
    check('checker nothing there', 'an empty directory is not a clean one: it says so and ends with status 2', None if code == 2 and 'NOTHING TO CHECK' in out else 'status %d: %s' % (code, out))
    os.makedirs(os.path.join(WORK, 'check', 'both'))
    shutil.copytree(os.path.join(WORK, 'check', 'aside'), os.path.join(WORK, 'check', 'both', 'a'))
    d = layout('both/b', results['noise-reference'])
    code, out = checked(os.path.join(WORK, 'check', 'both'))
    check('checker two runs below one directory', 'each smoothed table is compared with the averaged table of its own run', None if code == 0 else 'status %d: %s' % (code, verdicts(out)))
    shutil.copy(os.path.join(good.dir, PREFIX + 'MSER_median_raw.txt'), d + '/level4.1')
    code, out = checked(d)
    check('checker another averaged table', 'a smoothed table beside the averaged table of another run is not ok', None if code == 1 and verdicts(out)[PREFIX + 'MSER_median_full.txt'] == 'WRONG FIT' else 'status %d: %s' % (code, verdicts(out)))
    for n, value, verdict in (('zero', '0', 'SCALE<=0 in 1 of 2301 values'), ('nan', 'NaN', 'NOT FINITE in 1 of 2301 values')):
        d = layout('one-' + n, good)
        p = d + '/level5.1/' + PREFIX + 'MSER_0.5IQR_full.txt'
        lines = [l.split('\t') for l in read(p).splitlines()]
        lines[30][40] = value  # at a size that no averaged table has
        write(p, '\n'.join('\t'.join(l) for l in lines) + '\n')
        code, out = checked(d)
        check('checker one value is ' + n, 'one such value in a 0.5IQR table is found', None if code == 1 and verdicts(out)[PREFIX + 'MSER_0.5IQR_full.txt'] == verdict else 'status %d: %s' % (code, verdicts(out)))
    d = layout('sizes', good)
    p = d + '/level5.1/' + PREFIX + 'MSER_median_full.txt'
    write(p, ''.join(read(p).splitlines(True)[1:]))
    code, out = checked(d)
    check('checker other sizes', 'a smoothed table with a row less is not compared, and the status is 2', None if code == 2 and 'the sizes of the two tables differ' in out else 'status %d: %s' % (code, out[-300:]))
    code, out = checked(os.path.join(WORK, 'flow', 'normal'))
    check('checker a run of MAKflow', 'the run of level 4 and 5 by the jar under test is ok, status 0', None if code == 0 and len(verdicts(out)) == 6 else 'status %d: %s' % (code, verdicts(out)))
    code, out = checked(os.path.join(WORK, 'flow', 'mean'))
    check('checker a run of MAKflow', 'the run with MEDRMEAN is ok, status 0', None if code == 0 and len(verdicts(out)) == 2 else 'status %d: %s' % (code, verdicts(out)))
    code, out = checked(os.path.join(WORK, 'flow', 'mean-reference'))
    check('checker a run of MAKflow', 'in the same run by master it names the 0.5IQR table as a WRONG FIT, finds the second fit in the log, and ends with status 1', None if code == 1 and verdicts(out) == {
        FLOW + 'MEDRMEAN_0.5IQR_full.txt': 'WRONG FIT', FLOW + 'MEDRMEAN_median_full.txt': 'ok'} and 'the second fit was used 1 times' in out else 'status %d: %s' % (code, out))


if __name__ == '__main__':
    smoothing()
    flow()
    checker()
    print('ISSUE24 TOTAL pass=%d fail=%d' % (passed, failed))
    sys.exit(1 if failed else 0)
