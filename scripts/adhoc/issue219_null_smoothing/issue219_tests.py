#!/usr/bin/env python3
"""Date: 2027-01-01, changed 2027-01-02
Issues: realmarcin/MAK #219 (the smoothing of the null tables makes peaks of its own), #221 (the smoothed tables keep
    the small constant that is added before the fit), #225 (tables with negative medians are smoothed worse in log) and
    #226 (what the message on a scale table with zeros says).
Purpose: test one Miner.R and one MAK jar.
    1. tpsSmooth on surfaces without noise, sampled at the sizes that MakeNull uses for 2 to 200 genes and 2 to 100
       experiments: the smoothed table has no more peaks along the genes than the surface.
    2. The argument usePseudo, which older jars still give, changes nothing, and no constant is left in a table.
    3. Tables and vectors with negative values or with a zero as the lowest value, at small, middle and yeast sizes,
       with and without noise: not worse than the fit of master by more than MARGIN.
    4. Every smoothed table and vector is the fit that is asked for, made here by itself in R (issue 230), and the
       messages when a scale is at or below zero.
    5. MAKflow and its older variants at level 5: log is on when the parameter file does not set it, log = n gives
       other tables and the same vectors, and the log of level 5 says once that pseudo has no effect when the file
       sets it.
Usage: started by issue219_run_tests.sh, which sets the environment below.
Input: ISSUE219_* environment variables: WORK, MINER, JAR, JRI (directory of JRI.jar), JAVA, R (the program), FIXTURES
    (the expression data as the runner makes them), FIXTURE11 (feature data), JOBS (optional: R sessions at a time,
    default 3; the largest fits take more than 1 GB each); and R_LIBS.
Output: one directory for each case under WORK; one PASS or FAIL line for each check and a total on standard output;
    OBSERVED lines with the errors of part 3. Exit 0 if all checks pass, 1 if one does not."""
import math, os, random, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

ENV = os.environ
WORK, MINER = ENV['ISSUE219_WORK'], ENV['ISSUE219_MINER']
POOL = ThreadPoolExecutor(int(ENV.get('ISSUE219_JOBS') or '3'))
passed = failed = 0


def check(what, found):
    """found: None when the check holds, else what was found"""
    global passed, failed
    if found is None:
        passed += 1
        print('PASS ' + what, flush=True)
    else:
        failed += 1
        print('FAIL %s [%s]' % (what, str(found).replace(WORK, 'WORK').replace('\n', ' ')[:400]), flush=True)


def read(path):
    with open(path, errors='replace') as f:
        return f.read()


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(text)
    return path


# ------------------------------------------------------------------ surfaces and tables

# the sizes of MakeNull for -gmin 2 -gmax 200 -emin 2 -emax 100
GENES = list(range(2, 44)) + list(range(45, 86, 2)) + list(range(88, 128, 3)) + list(range(131, 172, 4)) + list(range(176, 197, 5)) + [200]
EXPS = list(range(2, 24)) + list(range(25, 46, 2)) + list(range(48, 67, 3)) + list(range(70, 91, 4)) + [95, 100]
assert (len(GENES), len(EXPS)) == (94, 48)
PART = (EXPS[:25], GENES[:50])  # 2 to 29 experiments and 2 to 59 genes, for what does not need the whole table

MEDIAN = lambda e, g: 0.05 + 1.0 / e + 0.5 / g                                  # falls with both sizes, no peak
SCALE = lambda e, g: 0.02 + 0.1 * e ** -0.7 * g ** -0.5                         # the same for a scale
WAVES = lambda e, g: MEDIAN(e, g) * (1 + 0.1 * math.sin(6 * math.log(g)))       # with peaks of its own
SIGNED = lambda e, g: MEDIAN(e, g) - 0.15                                       # falls below zero
LAST = lambda e, g: 0.0 if (e, g) == (PART[0][-1], PART[1][-1]) else MEDIAN(e, g) - MEDIAN(PART[0][-1], PART[1][-1])  # lowest value zero

# for part 3: surfaces with both signs, and the sizes of a small run, a middle one and the yeast example
SLOW = lambda e, g: math.exp(-e / 60.0) + 0.6 * math.exp(-g / 110.0)
BELOW = {'falls': lambda e, g: 0.12 * SLOW(e, g) - 0.14, 'rises': lambda e, g: 0.13 - 0.12 * SLOW(e, g), 'steep': lambda e, g: 1.0 / e + 0.5 / g - 0.1}
SIZES = {'small': ([2, 3, 4, 5, 6, 7, 8, 12, 20, 40], [2, 3, 4, 5, 6, 7, 8, 12, 20, 30, 45, 60]),
         'middle': ([e for e in EXPS if e <= 40], [g for g in GENES if g <= 80]), 'yeast': (EXPS, GENES)}
SEEDS = {'small': 5, 'middle': 3, 'yeast': 1}
NOISE = (0.0, 0.5, 2.0)  # percent of the range of the surface
# What the fit may be worse than that of master, in percent of the range: the typical error (root mean square), and the
# largest error of one value. Peaks along the genes: this many more in a table. With 2 percent noise the table "falls" at
# yeast sizes has 12, 0, 25, 0, 0, 5 and 0 peaks with the seeds 1 to 7, and none in the fit of master.
MARGIN = {'typical': lambda noise: 0.1 + 0.1 * noise, 'largest': lambda noise: 1.0 + noise, 'peaks': lambda noise: 5 + 5 * noise}


def table(f, sizes):
    """a table over both sizes as InterPolateNulls writes it"""
    exps, genes = sizes
    return 'NaN\t' + '\t'.join(map(str, genes)) + '\n' + ''.join('%d\t%s\n' % (e, '\t'.join(repr(f(e, g)) for g in genes)) for e in exps)


def vector(f, genes):
    """a table over the gene sizes as InterPolateNulls writes it"""
    return '\t'.join(map(str, genes)) + '\n' + '\t'.join(repr(f(100, g)) for g in genes) + '\n'


def numbers(path):
    return [[float(x) for x in l.split('\t')] for l in read(path).splitlines()]


def surface(f, sizes):
    return [[f(e, g) for g in range(sizes[1][0], sizes[1][-1] + 1)] for e in range(sizes[0][0], sizes[0][-1] + 1)]


def peaks(rows):
    """how many values along the genes are higher than both neighbours"""
    return sum(r[i - 1] < r[i] > r[i + 1] for r in rows for i in range(1, len(r) - 1))


def score(median, scale):
    """the calibrated score of blocks whose raw value stays the same, as in issue 219: for each number of experiments
    the value that scores 0.995 at 100 genes"""
    rows = []
    for m, s in zip(median, scale):
        x = m[98] + s[98] * math.tan(math.pi * 0.495)
        rows.append([0.5 + math.atan((x - a) / b) / math.pi for a, b in zip(m, s)])
    return rows


class Smoothing:
    """One R session that smooths the tables of one directory. tables: name without prefix and ending -> text."""

    def __init__(self, name, tables, sizes, pseudo=True, log=True):
        self.dir = os.path.join(WORK, 'smooth', name)
        for n, text in tables.items():
            write(os.path.join(self.dir, 'fx_nulls_%s_raw.txt' % n), text)
        (e0, e1), (g0, g1) = [(s[0], s[-1]) for s in sizes]
        t = lambda b: 'T' if b else 'F'
        script = 'library("fields")\nset.seed(759820)\nsource("%s")\nsetwd("%s")\n' % (MINER, self.dir)
        if any(n.startswith('FEAT') for n in tables):
            script += 'tpsSmooth1D("fx_nulls_",%d,%d, usePseudo=%s)\n' % (g0, g1, t(pseudo))
        script += 'tpsSmooth("fx_nulls_",%d,%d,%d,%d,usePseudo=%s, useLog=%s)\n' % (e0, e1, g0, g1, t(pseudo), t(log))
        self.exit, self.log = r_session(self.dir, script)

    def full(self, n):
        return numbers(os.path.join(self.dir, 'fx_nulls_%s_full.txt' % n))

    def text(self, n):
        return read(os.path.join(self.dir, 'fx_nulls_%s_full.txt' % n))

    def ending(self):
        return None if self.exit == 0 else 'exit %s: %s' % (self.exit, ' / '.join(l for l in self.log.splitlines() if l.startswith(('Error', 'NOT SMOOTHED'))))


def r_session(directory, script):
    write(directory + '.R', script)
    with open(directory + '.R') as i, open(directory + '.out', 'w') as o:
        code = subprocess.run([ENV['ISSUE219_R'], '--vanilla', '--no-echo'], stdin=i, stdout=o, stderr=subprocess.STDOUT, timeout=900).returncode
    return code, read(directory + '.out')


def off(got, want, part):
    """None when every value is finite and within a part of the range of the surface, else the worst"""
    if len(got) != len(want) or any(len(a) != len(b) for a, b in zip(got, want)):
        return 'another size'
    flat = [x for r in want for x in r]
    bad = sum(not math.isfinite(x) for r in got for x in r)
    if bad:
        return '%d values are not finite' % bad
    worst = max(abs(a - b) for r, s in zip(got, want) for a, b in zip(r, s)) / (max(flat) - min(flat))
    return None if worst <= part else 'off by up to %.3g percent of the range, the limit is %.3g' % (100 * worst, 100 * part)


def result(job, then):
    """the check of a smoothing, or how it ended when it did not end well"""
    try:
        return job.ending() or then(job)
    except (OSError, ValueError) as e:
        return repr(e)


# ------------------------------------------------------------------ parts

def start():
    """All sessions in R; the largest first."""
    whole, j = (EXPS, GENES), {}
    for n, f in (('MSER_median', MEDIAN), ('MSER_halfIQR', SCALE), ('FEMR_median', WAVES)):
        j['peaks ' + n] = POOL.submit(Smoothing, 'peaks-' + n, {n: table(f, whole)}, whole)
    for s in BELOW:
        for z in NOISE:
            j['below', 'yeast', s, z] = POOL.submit(Below, 'yeast', [(s, z)])
    j['below', 'middle'] = {s: POOL.submit(Below, 'middle', [(s, z) for z in NOISE] + ([('zero', z) for z in NOISE] if s == 'falls' else [])) for s in BELOW}
    j['below', 'small'] = POOL.submit(Below, 'small', [(s, z) for s in list(BELOW) + ['zero'] for z in NOISE])
    j['vectors'] = POOL.submit(Vectors)
    good = {'MSER_median': table(MEDIAN, PART), 'MSER_halfIQR': table(SCALE, PART), 'FEAT_median': vector(MEDIAN, GENES[:50]), 'FEAT_halfIQR': vector(SCALE, GENES[:50])}
    for log in (True, False):
        for pseudo in (True, False):
            j['good', log, pseudo] = POOL.submit(Smoothing, 'good-log-%s-pseudo-%s' % ('ny'[log], 'ny'[pseudo]), good, PART, pseudo, log)
    dice = random.Random(230)
    noisy = {'MSER_median': table(lambda e, g: MEDIAN(e, g) * (1 + 0.05 * dice.gauss(0, 1)), PART), 'FEAT_median': vector(lambda e, g: MEDIAN(e, g) * (1 + 0.05 * dice.gauss(0, 1)), PART[1])}
    for log in (True, False):
        j['noise', log, True] = POOL.submit(Smoothing, 'noise-log-%s-pseudo-y' % 'ny'[log], noisy, PART, True, log)
    for n, f in (('zero', LAST), ('negative', SIGNED)):
        for log in (True, False):
            for pseudo in (True, False):
                j[n, log, pseudo] = POOL.submit(Smoothing, '%s-log-%s-pseudo-%s' % (n, 'ny'[log], 'ny'[pseudo]), {'MSER_median': table(f, PART), 'FEAT_median': vector(f if n == 'negative' else lambda e, g: 1.0 / g - 1.0 / 59, PART[1])}, PART, pseudo, log)
    steep = lambda e, g: 0.3 * math.exp(-(e + g) / 3.0) + 1e-9 * math.exp(-(e + g) / 60.0)
    j['steep'] = {log: POOL.submit(Smoothing, 'steep-log-%s' % 'ny'[log], {'MSER_halfIQR': table(steep, PART)}, PART, True, log) for log in (True, False)}
    j['steep zero'] = POOL.submit(Smoothing, 'steep-zero', {'MSER_halfIQR': table(lambda e, g: 0.0 if (e, g) == (PART[0][-1], PART[1][-1]) else steep(e, g), PART)}, PART, True, False)
    zeros = {'MSER_halfIQR': table(lambda e, g: 0.0 if g < 7 and e < 6 or (e, g) in ((20, 2), (20, 10)) else SCALE(e, g), PART), 'FEAT_halfIQR': vector(lambda e, g: 0.0 if g < 7 or g == 10 else SCALE(e, g), GENES[:50])}
    j['zeros in a scale'] = {n: POOL.submit(Smoothing, 'zeros-in-' + n, {n: text, 'MSER_median': table(MEDIAN, PART)}, PART) for n, text in zeros.items()}
    # issue 228: on master these three are smoothed, and a small number of its own stands where the scale is zero
    row, low, single = (lambda f: lambda e, g: 0.0 if g == 2 else f(e, g)), (lambda f: lambda e, g: 0.0 if g < 5 else f(e, g) * (1 + 0.05 * dice.gauss(0, 1))), (lambda f: lambda e, g: 0.0 if (e, g) == (10, 10) else f(e, g))
    several = {'MSER_halfIQR': table(row(SCALE), PART), 'FEMR_halfIQR': table(single(SCALE), PART), 'FEAT_halfIQR': vector(low(SCALE), PART[1]), 'MSER_median': table(MEDIAN, PART)}
    j['zero scale'] = {n: POOL.submit(Smoothing, 'zero-scale-' + n.replace(' ', '-'), tables, PART) for n, tables in (
        ('a row', {'MSER_halfIQR': table(row(SCALE), PART), 'MSER_median': table(MEDIAN, PART)}), ('a vector', {'FEAT_halfIQR': vector(low(SCALE), PART[1]), 'MSER_median': table(MEDIAN, PART)}),
        ('a single one', {'MSER_halfIQR': table(single(SCALE), PART), 'MSER_median': table(MEDIAN, PART)}), ('an old table', {'MSER_0.5IQR': table(single(SCALE), PART), 'MSER_median': table(MEDIAN, PART)}), ('several', several),
        ('medians', {'MSER_median': table(row(MEDIAN), PART), 'FEMR_median': table(single(MEDIAN), PART), 'FEAT_median': vector(row(MEDIAN), PART[1]), 'MSER_halfIQR': table(SCALE, PART)}))}
    j['one number'] = {(log, pseudo): POOL.submit(Smoothing, 'one-number-log-%s-pseudo-%s' % ('ny'[log], 'ny'[pseudo]), {'MSER_median': table(lambda e, g: -0.25, PART)}, PART, pseudo, log) for log in (True, False) for pseudo in (True, False)}
    return j, {'MSER_median': MEDIAN, 'MSER_halfIQR': SCALE, 'FEMR_median': WAVES}


def peaks_of_its_own(j, surfaces):
    print('== 1. Peaks along the genes on surfaces without noise (issue 219) ==')
    whole, got = (EXPS, GENES), {}
    for n, f in surfaces.items():
        q, want = j['peaks ' + n].result(), surface(f, whole)
        if q.exit == 0:
            got[n] = q.full(n)
        check('%s: the smoothed table has no more peaks than the surface, which has %d' % (n, peaks(want)),
              result(q, lambda q: None if peaks(got[n]) <= peaks(want) else '%d peaks' % peaks(got[n])))
        check('%s: every value is within 0.5 percent of the range of the surface' % n, result(q, lambda q: off(got[n], want, 0.005)))
    want = peaks(score(surface(MEDIAN, whole), surface(SCALE, whole)))
    found = peaks(score(got['MSER_median'], got['MSER_halfIQR'])) if {'MSER_median', 'MSER_halfIQR'} <= set(got) else None
    check('the score of a fixed raw value has no more peaks with the smoothed tables than with the surfaces, which make %d' % want, None if found is not None and found <= want else '%s peaks' % found)


def constant(j):
    print('== 2. No constant, and usePseudo changes nothing (issue 221) ==')
    for log in (True, False):
        for kind, names in (('good', ('MSER_median', 'MSER_halfIQR', 'FEAT_median', 'FEAT_halfIQR')), ('zero', ('MSER_median', 'FEAT_median')), ('negative', ('MSER_median', 'FEAT_median'))):
            a, b = j[kind, log, True].result(), j[kind, log, False].result()
            for n in names:
                check('log = %s, %s %s: the same bytes with usePseudo T and F' % ('ny'[log], n, {'good': 'above zero', 'zero': 'with zero as its lowest value', 'negative': 'with negative values'}[kind]),
                      a.ending() or b.ending() or (None if a.text(n) == b.text(n) else 'the largest difference is %.3g' % max(abs(x - y) for r, s in zip(a.full(n), b.full(n)) for x, y in zip(r, s))))
    for kind in ('zero', 'negative'):
        a, b = j[kind, True, True].result(), j[kind, False, True].result()
        check('a table %s is fitted as it is: the same bytes with log = y and log = n' % {'zero': 'with zero as its lowest value', 'negative': 'with negative values'}[kind],
              a.ending() or b.ending() or (None if a.text('MSER_median') == b.text('MSER_median') else 'other bytes'))


# the fit of master with its default settings: the values moved above zero, with its constant left in, over the sizes
MASTER = '''library(fields)
for (f in list.files(".", "_raw[.]txt$", recursive = TRUE)) {
  l <- strsplit(readLines(f), "\\t"); one <- length(l) == 2
  if (one) { g <- as.numeric(l[[1]]); m <- as.numeric(l[[2]]) } else { g <- as.numeric(l[[1]][-1]); m <- do.call(rbind, lapply(l[-1], as.numeric)); e <- m[, 1]; m <- m[, -1] }
  shift <- max(0, -min(m)); v <- m + shift; v <- v + min(v[v > 0]) / 1000
  p <- if (one) matrix(exp(predict(sreg(g, log(v)), x = min(g):max(g))), ncol = 1)
       else matrix(predict(Tps(expand.grid(e, g), as.vector(v), scale.type = "unscaled"), x = as.matrix(expand.grid(min(e):max(e), min(g):max(g)))), ncol = max(g) - min(g) + 1)
  write(t(p - shift), sub("raw[.]txt$", "master.txt", f), ncolumns = ncol(p), sep = "\\t")
}
'''


class Case:
    """The sampled values of one surface with the noise of one seed, and how far two fits are from the surface"""

    def __init__(self, f, sizes, noise, seed):
        dice = random.Random(seed)
        self.want = surface(f, sizes)
        flat = [x for r in self.want for x in r]
        self.range = max(flat) - min(flat)
        self.cells = {(e, g): f(e, g) + noise / 100 * self.range * dice.gauss(0, 1) for e in sizes[0] for g in sizes[1]}

    def zero_lowest(self):
        """moves the values and the surface so that the lowest sampled value is exactly zero"""
        low = min(self.cells.values())
        self.cells = {k: v - low for k, v in self.cells.items()}
        self.want = [[x - low for x in r] for r in self.want]
        return self

    def crosses_zero(self, name):
        """an error if the sampled values do not hold both signs, and the case would not test what its name says"""
        if not min(self.cells.values()) < 0 < max(self.cells.values()):
            raise ValueError('%s does not hold both signs' % name)

    def errors(self, got):
        """typical error and largest error in percent of the range, and the peaks along the genes"""
        d = [abs(a - b) if math.isfinite(a) else math.inf for r, s in zip(got, self.want) for a, b in zip(r, s)]
        return 100 * math.sqrt(sum(x * x for x in d) / len(d)) / self.range, 100 * max(d) / self.range, peaks(got)


def compared(cases, ours, masters):
    """the means over the seeds: our three numbers, those of master, and what is too much (None if nothing)"""
    a, b = [[sum(x) / len(x) for x in zip(*(c.errors(t) for c, t in zip(cases, ts)))] for ts in (ours, masters)]
    return a, b


def verdict(name, noise, a, b):
    print('OBSERVED %s: typical error %.3f (master %.3f), largest %.2f (master %.2f) percent of the range, peaks %.1f (master %.1f)' % (name, a[0], b[0], a[1], b[1], a[2], b[2]))
    room = (MARGIN['typical'](noise), MARGIN['largest'](noise), MARGIN['peaks'](noise))
    wrong = ['%s %.3g, master %.3g' % (w, x, y) for w, x, y, m in zip(('typical error', 'largest error', 'peaks'), a, b, room) if not x <= y + m]
    return '; '.join(wrong) or None


class Below:
    """Tables with values below zero, or with a zero as the lowest, of one class of sizes, smoothed in one session with
    log = y, and by the fit of master"""

    def __init__(self, size, which):
        self.cases, tables = {}, {}
        for s, z in which:
            self.cases[s, z] = [Case(BELOW['steep' if s == 'zero' else s], SIZES[size], z, k) for k in range(1, 1 + (SEEDS[size] if z else 1))]
            for k, c in enumerate(self.cases[s, z]):
                if s == 'zero':
                    c.zero_lowest()
                else:
                    c.crosses_zero('the table %s at %s sizes' % (s, size))
                tables[self.name(s, z, k)] = table(lambda e, g: c.cells[e, g], SIZES[size])
        where = 'below-%s-%s' % (size, '-'.join('%s%g' % w for w in which))
        self.q = Smoothing(where, tables, SIZES[size], pseudo=True, log=True)
        self.code, self.log = r_session(self.q.dir + '-master', 'setwd("%s")\n%s' % (self.q.dir, MASTER))

    @staticmethod
    def name(s, z, k):
        return '%sN%dK%d_median' % (s, 10 * z, k + 1)

    def result(self, s, z):
        if self.q.exit or self.code:
            return None
        names = [self.name(s, z, k) for k in range(len(self.cases[s, z]))]
        return compared(self.cases[s, z], [self.q.full(n) for n in names], [numbers('%s/fx_nulls_%s_master.txt' % (self.q.dir, n)) for n in names])


VECTORS = {'falls': lambda e, g: 0.072 * math.exp(-g / 110.0) - 0.05, 'rises': lambda e, g: 0.05 - 0.072 * math.exp(-g / 110.0), 'steep': lambda e, g: 0.5 / g - 0.05, 'zero': lambda e, g: 0.5 / g - 0.05}


class Vectors:
    """The same for vectors over the gene sizes, each in a directory of its own"""

    def __init__(self):
        self.dir, self.cases = os.path.join(WORK, 'smooth', 'vectors'), {}
        for size in SIZES:
            genes = SIZES[size][1]
            for s, f in VECTORS.items():
                for z in NOISE:
                    self.cases[size, s, z] = [Case(f, ([100], genes), z, k) for k in range(1, 1 + (10 if z else 1))]
                    for k, c in enumerate(self.cases[size, s, z]):
                        if s == 'zero':
                            c.zero_lowest()
                        else:
                            c.crosses_zero('the vector %s at %s sizes' % (s, size))
                        write('%s/fx_nulls_FEAT_median_raw.txt' % self.at(size, s, z, k), vector(lambda e, g: c.cells[e, g], genes))
        calls = ''.join('setwd("%s"); tpsSmooth1D("fx_nulls_",2,%d, usePseudo=T)\n' % (self.at(*w, k), SIZES[w[0]][1][-1]) for w, cs in self.cases.items() for k in range(len(cs)))
        self.code, self.log = r_session(self.dir, 'library(fields)\nsource("%s")\n%ssetwd("%s")\n%s' % (MINER, calls, self.dir, MASTER))

    def at(self, size, s, z, k):
        return '%s/%s-%s-%g-%d' % (self.dir, size, s, z, k + 1)

    def result(self, *which):
        if self.code:
            return None
        # one value in each line, and along the genes here
        rows = lambda k, what: [[r[0] for r in numbers('%s/fx_nulls_FEAT_median_%s.txt' % (self.at(*which, k), what))]]
        n = range(len(self.cases[which]))
        return compared(self.cases[which], [rows(k, 'full') for k in n], [rows(k, 'master') for k in n])


def below_zero(j):
    print('== 3. Values below zero, or zero as the lowest value, log = y (issue 225) ==')
    for size in SIZES:
        for s in list(BELOW) + ([] if size == 'yeast' else ['zero']):
            for z in NOISE:
                run = (j['below', 'yeast', s, z] if size == 'yeast' else j['below', 'small'] if size == 'small' else j['below', 'middle']['falls' if s == 'zero' else s]).result()
                name = '%s table, %s, noise %g percent' % (size, 'zero as the lowest value' if s == 'zero' else s, z)
                try:
                    r = run.result(s, z)
                    found = verdict(name, z, *r) if r else run.q.ending() or 'the fit of master failed'
                except (OSError, ValueError) as e:
                    found = repr(e)
                check(name + ': not worse than the fit of master by more than the margin', found)
    v = j['vectors'].result()
    for which in v.cases:
        name = '%s vector, %s, noise %g percent' % (which[0], 'zero as the lowest value' if which[1] == 'zero' else which[1], which[2])
        try:
            r = v.result(*which)
            found = (verdict(name, which[2], *r) or (None if which[2] or r[0][1] <= 0.5 else 'the largest error is %.3g percent' % r[0][1])) if r else 'the smoothing ended with status %s' % v.code
        except (OSError, ValueError) as e:
            found = repr(e)
        check(name + ': not worse than the fit of master by more than the margin' + ('' if which[2] else ', and every value within 0.5 percent of the range'), found)
    for (log, pseudo), q in j['one number'].items():
        check('the same negative number everywhere, log = %s, usePseudo = %s: it is smoothed to that number' % ('ny'[log], 'FT'[pseudo]),
              result(q.result(), lambda q: None if all(abs(x + 0.25) < 1e-9 for r in q.full('MSER_median') for x in r) else 'another number'))


# the fit that is asked for, of every averaged table of some sessions, over the logarithms of both sizes, and of every
# vector, over the gene sizes: of the log of the values where that is asked for and all are above zero, else
# of the values as they are. Vectors do not follow log = n.
OWN = '''library(fields)
for (d in list.files(".", "^(good|noise|zero|negative)-log-[ny]-pseudo-y$")) for (f in list.files(d, "_raw[.]txt$", full.names = TRUE)) {
  l <- strsplit(readLines(f), "\\t"); one <- length(l) == 2
  g <- as.numeric(if (one) l[[1]] else l[[1]][-1]); m <- if (one) as.numeric(l[[2]]) else do.call(rbind, lapply(l[-1], as.numeric))
  log_ <- (one || grepl("-log-y-", d)) && all((if (one) m else m[, -1]) > 0); v <- if (one) m else as.vector(m[, -1]); if (log_) v <- log(v)
  all_ <- min(g):max(g); p <- if (one) predict(sreg(g, v), x = all_)
       else predict(Tps(as.matrix(expand.grid(log(m[, 1]), log(g))), v, scale.type = "unscaled"), x = as.matrix(expand.grid(log(min(m[, 1]):max(m[, 1])), log(all_))))
  if (log_) p <- exp(p)
  write(if (one) p else t(matrix(p, ncol = length(all_))), sub("raw[.]txt$", "own.txt", f), ncolumns = if (one) 1 else length(all_), sep = "\\t")
}
'''


def plain(j):
    print('== 4. The fit that is asked for (issue 230), and a scale at or below zero ==')
    # with noise the fit does not go through the sampled values, so a constant shows that is added and taken off again
    kinds = {'good': 'above zero', 'noise': 'above zero, with noise', 'zero': 'with zero as its lowest value', 'negative': 'with negative values'}
    runs = {(log, k): j[k, log, True].result() for log in (True, False) for k in kinds}
    d = os.path.join(WORK, 'smooth')
    code, out = r_session(os.path.join(d, 'own-fit'), 'setwd("%s")\n%s' % (d, OWN))
    for (log, k), q in runs.items():
        for n in ('MSER_median', 'MSER_halfIQR', 'FEAT_median', 'FEAT_halfIQR')[::1 if k == 'good' else 2]:
            way = 'the log of the values' if k in ('good', 'noise') and (log or n.startswith('FEAT')) else 'the values as they are'
            check('log = %s, %s %s: it is the fit of %s over %s, to a millionth of the range' % ('ny'[log], n, kinds[k], way, 'the gene sizes' if n.startswith('FEAT') else 'the logarithms of both sizes'),
                  result(q, lambda q: 'the fit to compare with failed' if code else off(q.full(n), numbers('%s/fx_nulls_%s_own.txt' % (q.dir, n)), 1e-6)))
    a, b, c = j['steep'][False].result(), j['steep'][True].result(), j['steep zero'].result()
    check('log = n, a scale that falls to nearly zero: R ends with an error, and the advice is to set log = y or to leave the setting out',
          None if a.exit and 'smoothed values are at or below zero' in a.log and 'Set log = y in the MAKflow parameter file, or leave the setting out' in a.log else a.ending() or 'it was smoothed')
    check('log = y, the same table: it is smoothed, and every value is above zero', result(b, lambda q: None if min(map(min, q.full('MSER_halfIQR'))) > 0 else 'a value at or below zero'))
    check('log = n, the same with a zero in the averaged table: the error names its size, and log = y is not advised, which would not help',
          None if c.exit and 'its averaged table is zero at 59 genes with 29 experiments' in c.log and 'Set log' not in c.log else '%s, %s' % (c.ending() or 'it was smoothed', [l for l in c.log.splitlines() if 'Set log' in l]))
    for n, where, helps in (('MSER_halfIQR', '2 to 6 genes with 2 to 5 experiments; 2, 10 genes with 20 experiments', 'a larger imin or jmin in the MAKflow parameter file, with new null tasks, or a run without the criterion MSER'),
                            ('FEAT_halfIQR', '2 to 6, 10 genes', 'a larger imin in the MAKflow parameter file, with new null tasks, or a run without the criterion FEAT')):
        q = j['zeros in a scale'][n].result()
        words = (n + '_raw.txt: ', 'smoothed values are at or below zero', 'its averaged table is zero at ' + where, 'A scale of zero gives no score. What helps: ' + helps)
        check('%s with zeros: R ends with an error that names the sizes and what helps, and leaves no smoothed table (issue 226)' % n,
              (None if q.exit else 'it was smoothed') or ', '.join('not said: ' + w for w in words if w not in q.log) or (None if not [f for f in os.listdir(q.dir) if f.endswith('full.txt')] else 'a smoothed table is left'))
    for n, tables in (('a row', {'MSER_halfIQR': '2 genes with 2 to 29 experiments'}), ('a vector', {'FEAT_halfIQR': '2 to 4 genes'}), ('a single one', {'MSER_halfIQR': '10 genes with 10 experiments'}),
                      ('an old table', {'MSER_0.5IQR': '10 genes with 10 experiments'}),
                      ('several', {'MSER_halfIQR': '2 genes with 2 to 29 experiments', 'FEMR_halfIQR': '10 genes with 10 experiments', 'FEAT_halfIQR': '2 to 4 genes'})):
        q = j['zero scale'][n].result()
        wrong = [x for x, at in tables.items() if not re.search(r'(?m)^NOT SMOOTHED fx_nulls_%s_raw[.]txt: its averaged table is zero at %s' % (re.escape(x), at), q.log)]
        fits, advice = re.findall(r'"(tpsSmooth(?:1D)? \d+ .*?)"', q.log), [l for l in q.log.splitlines() if 'A scale of zero gives no score. What helps: ' in l]
        check('a scale table with a zero, %s: R ends with an error before the first fit, names the table and the sizes, and gives the advice once (issue 228)' % n,
              (None if q.exit else 'it was smoothed') or (wrong and 'not named: %s' % wrong) or (fits and 'fitted: %s' % fits) or (None if len(advice) == 1 and advice[0].count('What helps') == 1 else 'advice: %s' % advice)
              or (None if not [f for f in os.listdir(q.dir) if f.endswith('full.txt')] else 'a smoothed table is left'))
    check('the same zeros in tables of the median: they are smoothed', result(j['zero scale']['medians'].result(), lambda q: None if all(q.full(n) for n in ('MSER_median', 'FEMR_median', 'FEAT_median', 'MSER_halfIQR')) else 'a table is empty'))


CLASSES = {'MAKflow': 'MAKflow', 'v1': 'MAKflow_v1', 'Cori': 'MAKflow_Cori_SLURM_v3', 'JBEI v2': 'MAKflow_JBEI_SLURM_v2'}
LEVEL4 = 'expr_main_nulls_abs000_g3_6_e3_6_n4_'


def level5(cls, setting):
    """Level 5 of one variant on averaged tables of MSER, FEMR and FEAT; setting: the line of the parameter file, or ''"""
    d = os.path.join(WORK, 'flow', '%s-%s' % (cls.replace(' ', '-'), setting.replace(' ', '').replace('=', '-') or 'not-set'))
    os.makedirs(d + '/level1.1')
    for f in ('expr_main.Rdata', 'expr_main_geneids.txt', 'expr_main_expids.txt'):
        shutil.copy(os.path.join(ENV['ISSUE219_FIXTURES'], f), d + '/level1.1/')
    shutil.copy(ENV['ISSUE219_FIXTURES'] + '/expr_main.txt', d)
    sizes = ([3, 4, 5, 6], [3, 4, 5, 6])
    for n, text in (('MSER_median', table(MEDIAN, sizes)), ('MSER_halfIQR', table(SCALE, sizes)), ('FEMR_median', table(MEDIAN, sizes)), ('FEMR_halfIQR', table(SCALE, sizes)), ('FEAT_median', vector(MEDIAN, sizes[1])), ('FEAT_halfIQR', vector(SCALE, sizes[1]))):
        write('%s/level4.1/%s%s_raw.txt' % (d, LEVEL4, n), text)
    write(d + '/flow.parameters', 'R = %s\nstart = 5\nstop = 5\ndata = expr_main.txt\ncrit = MSER_FEMR_feat\nfeat = %s/feat_main.txt\nlocalpath = %s/\nworkspace = %s\nabs = 0,0,0\nimin = 3\nimax = 6\njmin = 3\njmax = 6\nnsamp = 4\nmaxnulljobs = 3\n%s' % (
        MINER, ENV['ISSUE219_FIXTURE11'], os.path.dirname(d), os.path.basename(d), setting and setting + '\n'))
    jars = ENV['ISSUE219_JAR'] + ':' + ENV['ISSUE219_JRI'] + '/JRI.jar'
    env = dict(ENV, CLASSPATH=jars, PATH='%s:/usr/bin:/bin' % os.path.dirname(ENV['ISSUE219_R']))
    with open(d + '/flow.log', 'w') as o:
        code = subprocess.run([ENV['ISSUE219_JAVA'], '--enable-native-access=ALL-UNNAMED', '-Djava.library.path=' + ENV['ISSUE219_JRI'], 'DataMining.' + CLASSES[cls], '-parameters', 'flow.parameters'],
                              cwd=d, env=env, stdin=subprocess.DEVNULL, stdout=o, stderr=subprocess.STDOUT, timeout=180).returncode
    return d, code


def flows():
    print('== 5. Level 5 of MAKflow and its older variants ==')
    jobs = {(c, s): POOL.submit(level5, c, s) for c in CLASSES for s in ('', 'log = n', 'log = y', 'pseudo = y', 'pseudo = n')}
    where = {}
    for (c, s), job in jobs.items():
        d, code = job.result()
        where[c, s] = d
        script, out = '%s/level5.0/expr_main_smooth.R' % d, '%s/level5.1/expr_main_smooth.R.out' % d
        called = re.findall(r'^tpsSmooth\(.*useLog=([TF])\)', read(script), re.M) if os.path.isfile(script) else 'no script'
        made = sorted(f[len(LEVEL4):-9] for f in os.listdir(d + '/level5.1') if f.endswith('_full.txt')) if os.path.isdir(d + '/level5.1') else []
        wanted = 'F' if s == 'log = n' else 'T'
        check('%s, %s: the tables are fitted %s, and the six smoothed tables are in level5.1' % (c, s or 'no line for log in the parameter file', 'as they are' if wanted == 'F' else 'in log'),
              None if called == [wanted] and len(made) == 6 else 'useLog %s, smoothed %s, exit %s' % (called, made, code))
        said = read(out).count('The setting pseudo of the parameter file has no effect any more') if os.path.isfile(out) else 'no log'
        check('%s, %s: the log of level 5 says %s that pseudo has no effect' % (c, s or 'neither log nor pseudo set', 'once' if 'pseudo' in s else 'nowhere'), None if said == ('pseudo' in s) else 'said: %s' % said)
    for c in CLASSES:
        tables = {n: [read(p) if os.path.isfile(p) else None for p in ('%s/level5.1/%s%s_full.txt' % (where[c, s], LEVEL4, n) for s in ('log = n', 'log = y', ''))] for n in ('MSER_median', 'MSER_halfIQR', 'FEMR_median', 'FEMR_halfIQR', 'FEAT_median', 'FEAT_halfIQR')}
        wrong = [n for n, (plain_, log, unset) in tables.items() if None in (plain_, log, unset) or log != unset or (plain_ == log) != n.startswith('FEAT')]
        check('%s: log = n and log = y give different tables over both sizes and the same vectors, and no line for log gives those of log = y' % c, None if not wrong else 'not so for %s' % wrong)


if __name__ == '__main__':
    sessions, surfaces_ = start()
    peaks_of_its_own(sessions, surfaces_)
    constant(sessions)
    below_zero(sessions)
    plain(sessions)
    flows()
    print('ISSUE219 TOTAL pass=%d fail=%d' % (passed, failed))
    sys.exit(1 if failed else 0)
