#!/usr/bin/env python3
"""Date: 2027-01-01
Issues: realmarcin/MAK #219 (the smoothing of the null tables makes peaks of its own) and #221 (the smoothed tables
    keep the small constant that is added before the fit).
Purpose: test one Miner.R and one MAK jar.
    1. tpsSmooth on surfaces without noise, sampled at the sizes that MakeNull uses for 2 to 200 genes and 2 to 100
       experiments: the smoothed table has no more peaks along the genes than the surface.
    2. tpsSmooth and tpsSmooth1D: the constant. A table above zero is smoothed to the same bytes with and without it,
       and it is not left in a table that holds a zero.
    3. Tables with a zero or with negative medians: finite values near the surface. A scale table with zeros at several
       sizes has no scale there, and the smoothing stops.
    4. log = n: the fit of the plain values over the logarithms of the sizes, and the advice when it gives a scale at
       or below zero.
    5. MAKflow and its older variants at level 5: log is on when the parameter file does not set it.
Usage: started by issue219_run_tests.sh, which sets the environment below.
Input: ISSUE219_* environment variables: WORK, MINER, JAR, JRI (directory of JRI.jar), JAVA, R (the program), FIXTURES
    (the expression data as the runner makes them), FIXTURE11 (feature data); and R_LIBS.
Output: one directory for each case under WORK; one PASS or FAIL line for each check and a total on standard output.
    Exit 0 if all checks pass, 1 if one does not."""
import math, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

ENV = os.environ
WORK, MINER = ENV['ISSUE219_WORK'], ENV['ISSUE219_MINER']
POOL = ThreadPoolExecutor(int(ENV.get('ISSUE219_JOBS', '6')))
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
RISING = lambda e, g: 0.3 - MEDIAN(e, g)                                        # below zero at the small sizes
ZERO = lambda e, g, last=(100, 200): MEDIAN(e, g) - MEDIAN(*last)               # zero at the largest sizes only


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
    for n, f in (('falling', SIGNED), ('rising', RISING), ('zero', ZERO)):
        j['whole ' + n] = POOL.submit(Smoothing, 'whole-' + n, {'MSER_median': table(f, whole)}, whole)
    good = {'MSER_median': table(MEDIAN, PART), 'MSER_halfIQR': table(SCALE, PART), 'FEAT_median': vector(MEDIAN, GENES[:50]), 'FEAT_halfIQR': vector(SCALE, GENES[:50])}
    for log in (True, False):
        for pseudo in (True, False):
            j['good', log, pseudo] = POOL.submit(Smoothing, 'good-log-%s-pseudo-%s' % ('ny'[log], 'ny'[pseudo]), good, PART, pseudo, log)
    last = lambda e, g: ZERO(e, g, (PART[0][-1], PART[1][-1]))
    j['zero'] = POOL.submit(Smoothing, 'zero', {'MSER_median': table(last, PART), 'FEAT_median': vector(lambda e, g: 1.0 / g - 1.0 / 59, GENES[:50])}, PART)
    for n, f in (('zero', last), ('negative', SIGNED)):
        for pseudo in (True, False):
            j['plain', n, pseudo] = POOL.submit(Smoothing, 'plain-%s-pseudo-%s' % (n, 'ny'[pseudo]), {'MSER_median': table(f, PART)}, PART, pseudo, False)
    steep = lambda e, g: 0.3 * math.exp(-(e + g) / 3.0) + 1e-9 * math.exp(-(e + g) / 60.0)
    j['steep'] = {log: POOL.submit(Smoothing, 'steep-log-%s' % 'ny'[log], {'MSER_halfIQR': table(steep, PART)}, PART, True, log) for log in (True, False)}
    j['steep zero'] = POOL.submit(Smoothing, 'steep-zero', {'MSER_halfIQR': table(lambda e, g: 0.0 if (e, g) == (PART[0][-1], PART[1][-1]) else steep(e, g), PART)}, PART, True, False)
    zeros = lambda e, g: 0.0 if g < 7 else SCALE(e, g)
    j['zeros in a scale'] = {n: POOL.submit(Smoothing, 'zeros-in-' + n, {n: text, 'MSER_median': table(MEDIAN, PART)}, PART) for n, text in (('MSER_halfIQR', table(zeros, PART)), ('FEAT_halfIQR', vector(zeros, GENES[:50])))}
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
    print('== 2. The small constant (issue 221) ==')
    for log in (True, False):
        a, b = j['good', log, True].result(), j['good', log, False].result()
        for n in ('MSER_median', 'MSER_halfIQR') + (('FEAT_median', 'FEAT_halfIQR') if log else ()):
            check('log = %s, %s: a table above zero is smoothed to the same bytes with pseudo = y and pseudo = n' % ('ny'[log], n),
                  a.ending() or b.ending() or (None if a.full(n) == b.full(n) else 'the largest difference is %.3g' % max(abs(x - y) for r, s in zip(a.full(n), b.full(n)) for x, y in zip(r, s))))
    q = j['zero'].result()
    zero = lambda e, g: ZERO(e, g, (PART[0][-1], PART[1][-1]))
    small = min(zero(e, g) for e in PART[0] for g in PART[1] if zero(e, g) > 0) / 1000
    check('a table with a zero, log = y: the constant, %.3g, is not in the smoothed value at the zero' % small, result(q, lambda q: None if abs(q.full('MSER_median')[-1][-1]) < small / 5 else 'it is %.3g' % q.full('MSER_median')[-1][-1]))
    small = (1.0 / 57 - 1.0 / 59) / 1000
    check('a vector with a zero: the constant, %.3g, is not in the smoothed value at the zero' % small, result(q, lambda q: None if abs(q.full('FEAT_median')[-1][0]) < small / 5 else 'it is %.3g' % q.full('FEAT_median')[-1][0]))
    for n in ('zero', 'negative'):
        a, b = j['plain', n, True].result(), j['plain', n, False].result()
        check('log = n, a table with a %s: the same bytes with pseudo = y and pseudo = n' % ('zero' if n == 'zero' else 'negative value'), a.ending() or b.ending() or (None if a.full('MSER_median') == b.full('MSER_median') else 'other bytes'))


def shifted(j):
    print('== 3. Tables with a zero or with negative medians, log = y ==')
    for n, f, what in (('falling', SIGNED, 'negative medians at the large sizes'), ('rising', RISING, 'negative medians at the small sizes'), ('zero', ZERO, 'a zero')):
        check('a table with %s: every smoothed value is finite and within 1 percent of the range of its surface' % what,
              result(j['whole ' + n].result(), lambda q: off(q.full('MSER_median'), surface(f, (EXPS, GENES)), 0.01)))
    for n, q in j['zeros in a scale'].items():
        q = q.result()
        check('%s with zeros at 2 to 6 genes: no scale there without the constant, so R ends with an error that names the table and says that it holds a zero' % n,
              None if q.exit and n + '_raw.txt: ' in q.log and 'smoothed values are at or below zero' in q.log and 'its averaged table holds a zero' in q.log and not [f for f in os.listdir(q.dir) if f.endswith('full.txt')] else q.ending() or 'it was smoothed')
    for (log, pseudo), q in j['one number'].items():
        q = q.result()
        check('the same negative number everywhere, log = %s, pseudo = %s: R ends with an error that names the table and says why' % ('ny'[log], 'ny'[pseudo]),
              None if q.exit and 'MSER_median_raw.txt: every value is the same negative number' in q.log else q.ending() or 'it was smoothed')


def plain(j):
    print('== 4. log = n ==')
    q = j['good', False, True].result()
    d = os.path.join(WORK, 'smooth', 'own-fit')
    code, out = r_session(d, '''library(fields); d <- "%s"
for (n in c("MSER_median", "MSER_halfIQR")) {
  l <- strsplit(readLines(file.path(d, paste("fx_nulls_", n, "_raw.txt", sep = ""))), "\\t"); g <- as.numeric(l[[1]][-1]); m <- do.call(rbind, lapply(l[-1], as.numeric))
  fit <- Tps(as.matrix(expand.grid(log(m[, 1]), log(g))), as.vector(m[, -1]), scale.type = "unscaled")
  write(t(matrix(predict(fit, as.matrix(expand.grid(log(%d:%d), log(%d:%d)))), %d)), paste("%s", n, sep = "-"), ncolumns = %d, sep = "\\t") }
''' % (q.dir, PART[0][0], PART[0][-1], PART[1][0], PART[1][-1], PART[0][-1] - 1, d, PART[1][-1] - 1))
    for n in ('MSER_median', 'MSER_halfIQR'):
        check('log = n, %s: the table is the fit of the plain values over the logarithms of both sizes' % n, result(q, lambda q: 'the fit to compare with failed' if code else off(q.full(n), numbers('%s-%s' % (d, n)), 1e-5)))
    a, b, c = j['steep'][False].result(), j['steep'][True].result(), j['steep zero'].result()
    check('log = n, a scale that falls to nearly zero: R ends with an error, and the advice is to set log = y or to leave the setting out',
          None if a.exit and 'smoothed values are at or below zero' in a.log and 'Set log = y in the MAKflow parameter file, or leave the setting out' in a.log else a.ending() or 'it was smoothed')
    check('log = y, the same table: it is smoothed, and every value is above zero', result(b, lambda q: None if min(map(min, q.full('MSER_halfIQR'))) > 0 else 'a value at or below zero'))
    check('log = n, the same with a zero in the averaged table: the error says so, and log = y is not advised, which would not help',
          None if c.exit and 'its averaged table holds a zero' in c.log and 'Set log' not in c.log else '%s, %s' % (c.ending() or 'it was smoothed', [l for l in c.log.splitlines() if 'Set log' in l]))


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
    jobs = {(c, s): POOL.submit(level5, c, s) for c in CLASSES for s in ('', 'log = n', 'log = y')}
    for (c, s), job in jobs.items():
        d, code = job.result()
        script = '%s/level5.0/expr_main_smooth.R' % d
        called = re.findall(r'^tpsSmooth\(.*useLog=([TF])\)', read(script), re.M) if os.path.isfile(script) else 'no script'
        made = sorted(f[len(LEVEL4):-9] for f in os.listdir(d + '/level5.1') if f.endswith('_full.txt')) if os.path.isdir(d + '/level5.1') else []
        wanted = 'F' if s == 'log = n' else 'T'
        check('%s, %s: the tables are fitted %s, and the six smoothed tables are in level5.1' % (c, s or 'no line for log in the parameter file', 'as they are' if wanted == 'F' else 'in log'),
              None if called == [wanted] and len(made) == 6 else 'useLog %s, smoothed %s, exit %s' % (called, made, code))


if __name__ == '__main__':
    sessions, surfaces_ = start()
    peaks_of_its_own(sessions, surfaces_)
    constant(sessions)
    shifted(sessions)
    plain(sessions)
    flows()
    print('ISSUE219 TOTAL pass=%d fail=%d' % (passed, failed))
    sys.exit(1 if failed else 0)
