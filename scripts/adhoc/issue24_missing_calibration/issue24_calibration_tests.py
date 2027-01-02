#!/usr/bin/env python3
# Date: 2026-12-30
# Issue: realmarcin/MAK #24 (a calibration that is required and missing stops the score), #169 (one
#        method sets the null table paths of levels 7 and 15 of MAKflow), #171 (the mean setting of
#        MinerFast), #172 (the tables of ScoreMergedPairs), #173 (three small failures), #176 (a
#        parameter file that cannot be read), #177 (the tools load the tables of their own
#        criterion only), #178 (TF, feature and interaction tables), #180 (small things), #185 (a
#        criterion with TF, features or interactions and no data for it), #186 (what the message
#        about the parameter file says).
# Purpose: The tests that issue24_calibration_run_tests.sh starts. Every case is a run of a MAK
#          class in a JVM of its own, with real R and the Miner.R under test. The runs that must
#          not change are made with the reference jar and its Miner.R as well.
# Inputs:  environment variables ISSUE24_*, set by the runner.
# Outputs: standard output: PASS, FAIL and OBSERVED lines and a total; ISSUE24_WORK/ with a
#          directory per case.
# Usage:   through issue24_calibration_run_tests.sh
import math
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

E = {k[8:]: v for k, v in os.environ.items() if k.startswith('ISSUE24_')}
WORK, JRI, FIX, F11, F56 = E['WORK'], E['JRI'], E['FIXTURES'], E['FIXTURE11'], E['FIXTURE56']
JAVA = E['JAVA']
JARS = {'new': (E['JAR'], E['MINER']), 'ref': (E['REF_JAR'], E['REF_MINER'])}
WAY_OUT = 'To score without calibration use a nonull criterion'
passed = failed = 0
POOL = ThreadPoolExecutor(max_workers=int(os.environ.get('ISSUE24_JOBS') or '8'))

# component: its criterion, a nonull criterion, the names of its two paths, its place in the scores
C = {}
def component(name, median, scale, slot, nonull=None):
    C[name] = (name if not name.startswith('BINARY') else 'Binary' + name[6:], nonull or name + 'nonull', median, scale, slot)
for n in ('MSE', 'MSER', 'MSEC', 'MADR'):
    component(n, 'MEAN%s_PATH' % n, 'SD%s_PATH' % n, 1)
for n in ('FEM', 'FEMR', 'FEMC', 'LARS', 'LARSRE', 'LARSCE'):
    component(n, 'MEAN%s_PATH' % n, 'SD%s_PATH' % n, 2)
for n in ('', 'R', 'C'):
    component('KENDALL' + n, 'MEANKEND%s_PATH' % n, 'SDKENDALL%s_PATH' % n, 3)
    component('COR' + n, 'MEANCOR%s_PATH' % n, 'SDCOR%s_PATH' % n, 4)
    component('EUC' + n, 'MEANEUC%s_PATH' % n, 'SDEUC%s_PATH' % n, 5)
    component('SPEARMAN' + n, 'MEANSPEAR%s_PATH' % n, 'SDSPEAR%s_PATH' % n, 6, 'SPEARMAN%s_nonull' % n)
component('MEAN', 'MEANMEAN_PATH', 'SDMEAN_PATH', 0)
component('MEDRMEAN', 'MEANRMEAN_PATH', 'SDRMEAN_PATH', 0)
component('MEDCMEAN', 'MEANCMEAN_PATH', 'SDCMEAN_PATH', 0)
BINARY = {'BINARY' + n: ('MEANBINARY%s_PATH' % n, 'SDBINARY%s_PATH' % n) for n in ('', 'R', 'C')}
# R 4.3 and later cannot score these at all, with or without tables, on either jar
UNSCORED = ('LARS', 'LARSRE', 'LARSCE')

LABELS = open(os.path.join(WORK, 'labels.txt')).read().split() if os.path.isfile(os.path.join(WORK, 'labels.txt')) else []


def check(ok, what, seen: object = ''):
    global passed, failed
    if ok:
        passed += 1
    else:
        failed += 1
    print(('PASS ' if ok else 'FAIL ') + what + ('' if ok else ' [' + portable(str(seen))[:700] + ']'), flush=True)


def portable(s):
    for path, name in ((WORK, 'WORK'), (FIX, 'FIXTURES'), (F11, 'FIXTURE11')):
        s = s.replace(path, name)
    return s


def read(path):
    with open(path, encoding='utf-8', errors='replace') as f:
        return f.read()


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(text)
    return path


class Run:
    """What one JVM did: its directory, exit status, output, failure lines and scores."""
    dir, out, err, failure = '', '', '', ''
    status: object = None
    failures: list = []
    scores: list = []


def java(directory, jar, args, properties=(), timeout=150):
    """One JVM, with its standard output and standard error in files of the directory."""
    cp = os.pathsep.join((E['CLASSES'], jar, os.path.join(JRI, 'JRI.jar')))
    cmd = [JAVA, '--enable-native-access=ALL-UNNAMED', '-Djava.library.path=' + JRI] + list(properties) + ['-cp', cp] + args
    env = dict(os.environ, CLASSPATH=cp)
    r = Run()
    r.dir = directory
    with open(os.path.join(directory, 'stdout.log'), 'wb') as o, open(os.path.join(directory, 'stderr.log'), 'wb') as e:
        p = subprocess.Popen(cmd, cwd=directory, env=env, stdin=subprocess.DEVNULL, stdout=o, stderr=e)
        try:
            r.status = p.wait(timeout)
        except subprocess.TimeoutExpired:
            p.kill()
            p.wait()
            r.status = 'stopped by the test'
    r.out, r.err = read(os.path.join(directory, 'stdout.log')), read(os.path.join(directory, 'stderr.log'))
    r.failures = [l for l in r.err.split('\n') if l.startswith('MAK FAILED')]
    r.failure = r.failures[0] if len(r.failures) == 1 else '%d failure lines' % len(r.failures)
    r.scores = [l.split(' ')[1:] for l in r.out.split('\n') if l.startswith('SCORE ')]
    return r


def seen(r):
    return 'status %s; %s; %d scores' % (r.status, r.failure, len(r.scores))


def number(label):
    return LABELS.index(label) + 1


def named(directory, key):
    """The file of a path of the parameter file. A scale table has halfIQR in its name: its values are used as they are (issue 40)."""
    return os.path.join(directory, ('halfIQR_' if key.startswith('SD') else '') + key + '.txt')


def table(path, start, step, cells=None, genes=9, experiments=7, first=(2, 2)):
    """A made-up table: a line for each number of experiments, a column for each number of genes.
    cells replaces single cells, by (genes, experiments)."""
    lines = []
    for j in range(experiments):
        lines.append('\t'.join((cells or {}).get((first[0] + i, first[1] + j), '%.4f' % value(start, step, first[0] + i, first[1] + j, first)) for i in range(genes)))
    return write(path, '\n'.join(lines) + '\n')


def value(start, step, genes, experiments, first=(2, 2)):
    return start + step * (genes - first[0]) + 3 * step * (experiments - first[1])


def parameters(directory, side, criterion, paths, pre=None, edits=()):
    """The parameter file of the issue 11 fixture for one criterion, with the paths given."""
    p = read(os.path.join(F11, 'params_main.template.txt'))
    p = p.replace('__OUTDIR__', directory).replace('__FIXDIR__', FIX).replace('__RMETHODS__', JARS[side][1])
    for old, new in (('CRIT_TYPE_INDEX = 198 ', 'CRIT_TYPE_INDEX = %d ' % number(criterion)),
                     ('PRECRIT_TYPE_INDEX = 38 ', 'PRECRIT_TYPE_INDEX = %d ' % number(pre or criterion))) + tuple(edits):
        if ('\n' + old) not in p:
            raise ValueError('not in the parameter file: ' + old)
        p = p.replace('\n' + old, '\n' + new, 1)
    p += ''.join('\n%s = %s #' % kv for kv in paths.items()) + '\n'
    return write(os.path.join(directory, 'params.txt'), p)


def fresh(name):
    d = os.path.join(WORK, 'runs', name)
    os.makedirs(d)
    return d


def tables(directory, names, cells=None):
    """Good tables for the components, each with numbers of its own; cells: {(name, 0 or 1): {...}}"""
    paths = {}
    for n in names:
        k = sorted(C).index(n)
        for which, (key, start, step) in enumerate(((C[n][2], 0.30 + 0.01 * k, 0.003), (C[n][3], 0.10 + 0.005 * k, 0.002))):
            paths[key] = table(named(directory, key), start, step, (cells or {}).get((n, which)))
    return paths


def pair(name, genes, experiments):
    k = sorted(C).index(name)
    return (float('%.4f' % value(0.30 + 0.01 * k, 0.003, genes, experiments)), float('%.4f' % value(0.10 + 0.005 * k, 0.002, genes, experiments)))


def probe(name, side, criterion, paths_of, blocks, pre=None, which='full', edits=()):
    d = fresh(name + '-' + side)
    paths = paths_of(d)
    p = parameters(d, side, criterion, paths, pre, edits)
    return java(d, JARS[side][0], ['Issue24Probe', p] + blocks, ['-Dissue24.criterion=' + which])


B43, B53, B34 = '1,2,3,4/1,2,3', '1,2,3,4,9/1,2,3', '1,2,3/1,2,3,5'
BIG = '1,2,3,4,5,6,7,8,9,10,11,12/1,2,3,4,5,6,7,8,9,10'


def numbers(text):
    return [float.fromhex(x) for x in text.split(',')]


def without(paths, *keys):
    return {k: v for k, v in paths.items() if k not in keys}


def loading(r, name, criterion, key, path):
    return (r.status == 1 and len(r.failures) == 1 and not r.scores and 'READY' not in r.out and 'stage=loading the null tables; ' in r.failure
            and 'the null table of %s for the criterion %s cannot be loaded: %s = %s' % (name, criterion, key, path) in r.failure and WAY_OUT in r.failure)


def stopped(r, name, genes, experiments, done=0):
    return (r.status == 1 and len(r.failures) == 1 and len(r.scores) == done
            and re.search(r'no calibration for %s in the criterion \S+ at %d genes and %d experiments: ' % (name, genes, experiments), r.failure) is not None
            and 'covers 2 to 10 genes and 2 to 8 experiments' in r.failure and WAY_OUT in r.failure)


def components():
    print('== 1. Every component, alone: complete tables, tables that are missing or cannot be read, and cells ==')
    jobs = {}
    for n in C:
        crit, nonull, median, scale, slot = C[n]
        full = lambda d, n=n: tables(d, [n])
        blocks = [B43, B34] if n not in UNSCORED else [B43]
        for side in ('new', 'ref'):
            jobs[n, 'complete', side] = POOL.submit(probe, n + '-complete', side, crit, full, blocks)
            jobs[n, 'nonull', side] = POOL.submit(probe, n + '-nonull', side, nonull, lambda d: {}, blocks)
        jobs[n, 'nonull with tables'] = POOL.submit(probe, n + '-nonull-with-tables', 'new', nonull, full, blocks)
        def gone(d, n=n, key=median):
            return dict(tables(d, [n]), **{key: os.path.join(d, 'no-such-file.txt')})
        def garbage(d, n=n, key=median):
            return dict(tables(d, [n]), **{key: write(os.path.join(d, 'garbage.txt'), 'no\tnumber\nin\there\n')})
        jobs[n, 'not given'] = POOL.submit(probe, n + '-not-given', 'new', crit, lambda d: {}, [B43])
        jobs[n, 'scale not given'] = POOL.submit(probe, n + '-scale-not-given', 'new', crit, lambda d, n=n, s=scale: without(tables(d, [n]), s), [B43])
        jobs[n, 'gone'] = POOL.submit(probe, n + '-gone', 'new', crit, gone, [B43])
        jobs[n, 'garbage'] = POOL.submit(probe, n + '-garbage', 'new', crit, garbage, [B43])
        for what, which, cell in (('NA median', 0, 'NA'), ('NaN median', 0, 'NaN'), ('NaN scale', 1, 'NaN'), ('infinite scale', 1, 'Inf'), ('zero scale', 1, '0'), ('negative scale', 1, '-0.1')):
            jobs[n, what] = POOL.submit(probe, n + '-' + what.replace(' ', '-'), 'new', crit, lambda d, n=n, w=which, c=cell: tables(d, [n], {(n, w): {(4, 3): c}}), [B43])
    done = {k: j.result() for k, j in jobs.items()}
    for n in C:
        crit, nonull, median, scale, slot = C[n]
        new, ref = done[n, 'complete', 'new'], done[n, 'complete', 'ref']
        if n in UNSCORED:
            check(new.status == ref.status == 1 and 'R returned no result' in new.failure and 'R returned no result' in ref.failure,
                  n + ' complete tables: R cannot score it, on master too, and the tables are not the reason', seen(new) + ' / ' + seen(ref))
        else:
            check(new.status == 0 and len(new.scores) == 2 and new.scores == ref.scores, n + ' complete tables: the scores of two blocks are those of master to the last bit', seen(new) + ' ' + str(new.scores) + ' / ' + str(ref.scores))
            bad = []
            for (block, calibrated, raw), (g, e) in zip(new.scores, ((4, 3), (3, 4))):
                m, s = pair(n, g, e)
                want = 0.5 + math.atan((numbers(raw)[slot] - m) / s) / math.pi
                if abs(numbers(calibrated)[slot] - want) > 1e-12:
                    bad.append('%s: %r, not %r' % (block, numbers(calibrated)[slot], want))
            check(len(new.scores) == 2 and not bad, n + ' complete tables: the calibrated value is that of the cell of its own table for the size of the block', bad or seen(new))
        new, ref = done[n, 'nonull', 'new'], done[n, 'nonull', 'ref']
        if n in UNSCORED:
            check(new.status == 1 and 'R returned no result' in new.failure, n + ' nonull without a table: the tables are loaded or not asked for, and R cannot score it', seen(new))
        elif ref.status == 0 and len(ref.scores) == 2:
            check(new.status == 0 and new.scores == ref.scores and all(numbers(s[1])[slot] in (numbers(s[2])[slot], 0.0) for s in new.scores),
                  n + ' nonull without a table: scored, raw, as on master to the last bit', seen(new) + ' ' + str(new.scores) + ' / ' + str(ref.scores))
        else:
            check(new.status == 0 and len(new.scores) == 2 and all(numbers(s[1])[slot] == numbers(s[2])[slot] != 0 for s in new.scores),
                  n + ' nonull without a table: scored, raw; master asks for a table of it and ends', seen(new) + ' ' + str(new.scores))
            q = probe(n + '-nonull-with-tables', 'ref', nonull, lambda d, n=n: tables(d, [n]), [B43])
            print('OBSERVED master, %s without a table: %s; with its tables: %s' % (nonull, seen(ref), 'calibrated %s, raw %s, now both %s' % (numbers(q.scores[0][1])[slot], numbers(q.scores[0][2])[slot], numbers(new.scores[0][1])[slot]) if q.scores and new.scores else seen(q)))
        if n not in UNSCORED:
            r = done[n, 'nonull with tables']
            check(r.status == 0 and len(r.scores) == 2 and r.scores == new.scores, n + ' nonull with its tables given: the same raw scores', seen(r) + ' ' + str(r.scores))
        check(loading(done[n, 'not given'], n, crit, median, '(not given)'), n + ' no table given: the run stops when the tables are loaded, status 1, criterion, component and path named', seen(done[n, 'not given']))
        check(loading(done[n, 'scale not given'], n, crit, scale, '(not given)'), n + ' only the scale not given: the same, and the scale is named', seen(done[n, 'scale not given']))
        r = done[n, 'gone']
        check(loading(r, n, crit, median, os.path.join(r.dir, 'no-such-file.txt')), n + ' a table that is not there: the same, with the path', seen(r))
        r = done[n, 'garbage']
        check(loading(r, n, crit, median, os.path.join(r.dir, 'garbage.txt')), n + ' a table without a number: the same, with the path', seen(r))
        for what in ('NA median', 'NaN median', 'NaN scale', 'infinite scale', 'zero scale', 'negative scale'):
            check(stopped(done[n, what], n, 4, 3), n + ' ' + what + ': the block is not scored; component, sizes and range of the table named', seen(done[n, what]))


def joined():
    print('== 2. Joined criteria, two blocks in turn, sizes outside the table, the preliminary criterion ==')
    r = probe('joined-missing', 'new', 'MSECnonull_KENDALLC_FEMC', lambda d: tables(d, ['FEMC']), [B43])
    check(loading(r, 'KENDALLC', 'MSECNONULL_KENDALLC_FEMC', 'MEANKENDC_PATH', '(not given)') or loading(r, 'KENDALLC', 'MSECnonull_KENDALLC_FEMC', 'MEANKENDC_PATH', '(not given)'),
          'one nonull component and one missing table: the run stops for the other component', seen(r))
    r = probe('joined-cell', 'new', 'MSECnonull_KENDALLC_FEMC', lambda d: tables(d, ['KENDALLC', 'FEMC'], {('FEMC', 0): {(4, 3): 'NA'}}), [B43])
    check(stopped(r, 'FEMC', 4, 3), 'one nonull component and one missing cell: the block stops for the other component', seen(r))
    for crit, names in (('MSECnonull_KENDALLC_FEMC', ['KENDALLC', 'FEMC']), ('MSEC_KENDALLC_FEMC', ['MSEC', 'KENDALLC', 'FEMC']), ('MSEC_KENDALLCnonull_FEMC', ['MSEC', 'FEMC']),
                        ('MSE_KENDALL_SPEARMAN_FEM', ['MSE', 'KENDALL', 'SPEARMAN', 'FEM'])):
        a, b = (probe('joined-complete-' + crit, s, crit, lambda d: tables(d, names), [B43, B34, B53, BIG]) for s in ('new', 'ref'))
        check(a.status == 0 and len(a.scores) == 4 and a.scores == b.scores, crit + ' with complete tables: four blocks, one larger than the table, as on master to the last bit', seen(a) + ' / ' + seen(b))
    a = probe('large', 'new', 'MSEC', lambda d: tables(d, ['MSEC']), [BIG])
    m, s = pair('MSEC', 10, 8)
    check(a.status == 0 and len(a.scores) == 1 and abs(numbers(a.scores[0][1])[1] - (0.5 + math.atan((numbers(a.scores[0][2])[1] - m) / s) / math.pi)) < 1e-12,
          'a block above the table takes its last line and column, as before', seen(a))
    hole = lambda d: tables(d, ['MSEC'], {('MSEC', 0): {(5, 3): 'NA'}})
    r = probe('two-blocks', 'new', 'MSEC', hole, [B43, B53])
    check(stopped(r, 'MSEC', 5, 3, 1) and r.scores[0][0] == B43, 'two blocks in turn, the second without a cell: the first is scored, the second stops and does not take the pair of the first', seen(r))
    q = probe('two-blocks', 'ref', 'MSEC', hole, [B43, B53])
    print('OBSERVED master, the same two blocks: %s; the second block: calibrated %s, raw %s' % ((seen(q),) + tuple(numbers(q.scores[1][k])[1] for k in (1, 2)) if len(q.scores) == 2 else (seen(q), None, None)))
    small = (('IMIN = 2 ', 'IMIN = 4 '),)
    low = lambda d: {k: table(named(d, k), a, 0.002, first=(4, 2), genes=7) for k, a in (('MEANMSEC_PATH', 0.4), ('SDMSEC_PATH', 0.1))}
    r = probe('small', 'new', 'MSEC', low, ['1,2,3/1,2,3,5'], edits=small)
    check(r.status == 1 and not r.scores and 'no calibration for MSEC in the criterion MSEC at 3 genes and 4 experiments: ' in r.failure and 'covers 4 to 10 genes' in r.failure,
          'a block below the smallest size has no cell and is not scored', seen(r))
    q = probe('small', 'ref', 'MSEC', low, ['1,2,3/1,2,3,5'], edits=small)
    print('OBSERVED master, a block below the smallest size: %s%s' % (seen(q), '; calibrated %s, raw %s' % tuple(numbers(q.scores[0][k])[1] for k in (1, 2)) if q.scores else ''))
    r = probe('pre-missing', 'new', 'FEMC', lambda d: tables(d, ['FEMC']), [B43], pre='MSEC')
    check(r.status == 1 and 'the null table of MSEC for the preliminary criterion MSEC cannot be loaded: MEANMSEC_PATH = (not given)' in r.failure and not r.scores,
          'a preliminary criterion without its table: the run stops when the tables are loaded', seen(r))
    r = probe('pre-nonull', 'new', 'FEMC', lambda d: tables(d, ['FEMC']), [B43], pre='MSECnonull', which='pre')
    check(r.status == 0 and len(r.scores) == 1, 'a nonull preliminary criterion needs no table, whatever the full one is', seen(r))
    r = probe('pre-other', 'new', 'FEMC', lambda d: tables(d, ['FEMC', 'MSEC']), [B43], pre='MSEC', which='pre')
    check(r.status == 1 and not r.scores and 'no null table of MSEC is loaded, because a preliminary criterion is scored with the tables of the full criterion, here FEMC' in r.failure,
          'a preliminary criterion with a component that the full one has not: it has no table to be scored with (issue 12), and stops', seen(r))
    q = probe('pre-other', 'ref', 'FEMC', lambda d: tables(d, ['FEMC', 'MSEC']), [B43], pre='MSEC', which='pre')
    print('OBSERVED master, the same preliminary criterion: %s%s' % (seen(q), '; calibrated %s, raw %s' % tuple(numbers(q.scores[0][k])[1] for k in (1, 2)) if q.scores else ''))
    for crit, key, comp in (('Binary', 'MEANBINARY_PATH', 'Binary'), ('BinaryR', 'MEANBINARY_PATH', 'Binary'), ('BinaryC', 'MEANBINARY_PATH', 'Binary')):
        r = probe('binary-' + crit, 'new', crit, lambda d: {}, [B43])
        check(loading(r, comp, crit, key, '(not given)'), crit + ' without a table is refused with status 1' + ('' if crit == 'Binary' else ' and asks for the table of Binary (issue 174)'), seen(r))
    # TF, features and interactions
    for crit, comp, key, data in (('MAXTF', 'MAXTF', 'MEANTF_PATH', {'TFTARGETMAP_PATH': 'tf_map.txt'}), ('feat', 'feat', 'MEANFEAT_PATH', {'FEAT_DATA_PATH': 'feat_main.txt'}),
                                  ('inter', 'inter', 'MEANINTERACT_PATH', {'INTERACT_DATA_PATH': 'feat_main.txt'})):
        name = 'other-' + comp
        ed = tuple((k + ' =  #', k + ' = %s #' % os.path.join(F11, v)) for k, v in data.items())
        r = probe(name, 'new', crit, lambda d: {k: os.path.join(d, 'no-such-file.txt') for k in (key, key.replace('MEAN', 'SD'))}, [B43], edits=ed)
        check(r.status == 1 and len(r.failures) == 1 and 'cannot be loaded: %s = %s' % (key, os.path.join(r.dir, 'no-such-file.txt')) in r.failure and 'READY' not in r.out,
              comp + ': a table that is not there stops the run with status 1 and the path', seen(r))


def labels():
    print('== 3. The labels: which components need a null ==')
    out = {}
    for side in ('new', 'ref'):
        r = java(fresh('labels-' + side), JARS[side][0], ['Issue24Labels'])
        # by the number too: MSEC_inter is in the list twice
        out[side] = {(l.split(' ')[2], l.split(' ')[3], l.split(' ')[1]): l for l in r.out.split('\n') if l.startswith('LABEL ')}
    differ = sorted({k[0] for k in out['new'] if re.sub(r'(neednull|requires_null)=\S+', '', out['new'][k]) != re.sub(r'(neednull|requires_null)=\S+', '', out['ref'][k])})
    check(len(out['new']) == 2 * len(LABELS) == 464 and not differ, 'all 232 labels, with and without USE_MEAN: nothing but the flags of the nulls differs from master', differ)
    change = sorted({k[0] for k in out['new'] if out['new'][k] != out['ref'][k]})
    check(change == sorted(['MADRnonull_noninvert', 'MADRnonull', 'LARSnonull', 'LARSREnonull', 'LARSCEnonull', 'SPEARMANC_nonull', 'SPEARMANR_nonull', 'SPEARMAN_nonull']),
          'the flags change for the eight nonull labels that were not recognised, and for no other', change)
    wrong = []
    for i, l in enumerate(LABELS):
        flags = re.search(r'neednull=\[([^]]*)\]', out['new'][l, 'USE_MEAN=false', str(i + 1)]).group(1).split(',')
        parts = l.upper().replace('_NONULL', 'NONULL').split('_')
        want = ['true'] * 8
        for p in parts:
            q = p[:-6] if p.endswith('NONULL') else None
            if q in C:
                want[C[q][4]] = 'false'
            elif q in BINARY:
                want[7] = 'false'
        if flags != want:
            wrong.append((l, flags))
    check(not wrong, 'the flag of a component is off exactly when its own name in the label is nonull', wrong)


def files(d):
    """What a run left in its directory, besides what the test put there."""
    given = ('params.txt', 'stdout.log', 'stderr.log', 'blocks_trajectory.txt', 'blocks_pairs.txt', 'overlap_pairs.txt', 'blocks_groups.txt', 'tree_levels.txt')
    return sorted(f for f in os.listdir(d) if f not in given and not f.endswith('_PATH.txt'))


def body(path):
    return re.sub(r'(?m)^#.*?Runtime: [0-9.E-]+', '#', read(path))


def outputs(d):
    return {f: body(os.path.join(d, f)) for f in files(d) if 'parameters' not in f}


def tool(name, side, criterion, paths_of, main, args, inputs=(), pre=None, edits=(), timeout=150):
    d = fresh(name + '-' + side)
    paths = paths_of(d)
    parameters(d, side, criterion, paths, pre, edits)
    for f in inputs:
        shutil.copy(os.path.join(F56, f), d)
    return java(d, JARS[side][0], [main] + args, timeout=timeout)


def miners():
    print('== 4. The miners and the list tools ==')
    MINER, ARGS = 'DataMining.RunMiner', ['-param', 'params.txt', '-debug', '0']
    three = ['MSEC', 'KENDALLC', 'FEMC']
    whole = lambda d: tables(d, three)
    hole = lambda d: tables(d, three, {('KENDALLC', 1): {(5, 3): '0'}})
    a, b = (tool('miner-complete', s, 'MSEC_KENDALLC_FEMC', whole, MINER, ARGS) for s in ('new', 'ref'))
    check(a.status == b.status == 0 and len(outputs(a.dir)) == 3 and outputs(a.dir) == outputs(b.dir), 'a search with complete tables: trajectory and rankings as on master', seen(a) + str(files(a.dir)))
    r = tool('miner-cell', 'new', 'MSEC_KENDALLC_FEMC', hole, MINER, ARGS)
    left = [f for f in files(r.dir) if 'failed' not in f]
    check(r.status == 1 and len(r.failures) == 1 and 'no calibration for KENDALLC in the criterion MSEC_KENDALLC_FEMC at 5 genes and 3 experiments' in r.failure and 'block=none' not in r.failure and not left,
          'a search that meets a missing cell: status 1, one message with component, sizes and block, and no trajectory or ranking', seen(r) + str(left))
    q = tool('miner-cell', 'ref', 'MSEC_KENDALLC_FEMC', hole, MINER, ARGS)
    print('OBSERVED master, the same search: %s; files %s' % (seen(q), files(q.dir)))
    SB, SA = 'DataMining.util.ScoreBlocks', ['-bic', 'blocks_trajectory.txt', '-param', 'params.txt', '-crits', 'MSEC_KENDALLC_FEMC']
    listed = ['blocks_trajectory.txt']
    a = tool('scoreblocks-complete', 'new', 'MSEC_KENDALLC_FEMC', whole, SB, SA, listed)
    b = tool('scoreblocks-complete', 'ref', 'MSEC_KENDALLC_FEMC', whole, SB, SA, listed)
    check(a.status == b.status == 0 and outputs(a.dir) and outputs(a.dir) == outputs(b.dir), 'ScoreBlocks with complete tables: the results of master', seen(a) + str(files(a.dir)) + seen(b) + str(files(b.dir)))
    r = tool('scoreblocks-cell', 'new', 'MSEC_KENDALLC_FEMC', hole, SB, SA, listed)
    check(r.status == 1 and len(r.failures) == 1 and 'no calibration for KENDALLC' in r.failure and 'at 5 genes and 3 experiments' in r.failure and not files(r.dir),
          'ScoreBlocks that meets a missing cell at its second block: status 1, one message, no result file', seen(r) + str(files(r.dir)))
    PAIRS, PA = 'DataMining.util.ScoreMergedPairs', ['overlap_pairs.txt', 'blocks_pairs.txt', os.path.join(F11, 'expr_main.txt'), 'params.txt']
    # the tool does not end by itself after its work, so only its refusals are run here, with a short limit; the issue 56 tests have the rest
    listed = ['overlap_pairs.txt', 'blocks_pairs.txt']
    for missing in three:
        r = tool('pairs-without-' + missing, 'new', 'FEMCnonull', lambda d: tables(d, [n for n in three if n != missing]), PAIRS, PA, listed, 'MSECnonull', timeout=20)
        check(loading(r, missing, 'MSEC_KENDALLC_FEMC', C[missing][2], '(not given)') and not files(r.dir), 'ScoreMergedPairs without the table of %s: status 1, the table named, no result file' % missing, seen(r) + str(files(r.dir)))
    r = tool('pairs-cell', 'new', 'MSEC_KENDALLC_FEMC', hole, PAIRS, PA, listed, 'MSECnonull', timeout=20)
    check(r.status == 1 and 'no calibration for KENDALLC' in r.failure and 'at 5 genes and 3 experiments' in r.failure and not files(r.dir), 'ScoreMergedPairs that meets a missing cell: status 1, one message, no result file', seen(r) + str(files(r.dir)))

    print('== 5. MinerFast and the mean (issue 171) ==')
    FAST = 'Issue54FastRun'
    seq = (('RUN_SEQUENCE = sS ', 'RUN_SEQUENCE = sSBNM '),)
    mean = seq + (('USE_MEAN = false ', 'USE_MEAN = true '),)
    a, b = (tool('fast-mean', s, 'FEMCnonull', lambda d: tables(d, ['MEDCMEAN']), FAST, ARGS, (), 'MSECnonull', mean) for s in ('new', 'ref'))
    check(a.status == b.status == 0 and 'ISSUE54 MINER DataMining.MinerFast' in a.out and len(outputs(a.dir)) == 3 and outputs(a.dir) == outputs(b.dir),
          'MinerFast with USE_MEAN true, over all four kinds of stages: trajectory and rankings as on master', seen(a) + str(files(a.dir)) + seen(b))
    a, b = (tool('fast-mean-tables', s, 'MSEC_KENDALLC_FEMC', lambda d: tables(d, three + ['MEDCMEAN']), FAST, ARGS, (), 'MSECnonull', mean) for s in ('new', 'ref'))
    check(a.status == b.status == 0 and len(outputs(a.dir)) == 3 and outputs(a.dir) == outputs(b.dir), 'the same with a criterion of three calibrated components', seen(a) + seen(b))
    trajectory = lambda r: [l.split('\t')[2:4] for f, t in outputs(r.dir).items() if f.endswith('_toplist.txt') for l in t.split('\n')[1:] if l]
    for k, s in (('sS', ()), ('sSBNM', seq)):
        a = tool('fast-no-mean-' + k, 'new', 'FEMCnonull', lambda d: {}, FAST, ARGS, (), 'MSECnonull', s)
        m = tool('miner-no-mean-' + k, 'new', 'FEMCnonull', lambda d: {}, MINER, ARGS, (), 'MSECnonull', s)
        b = tool('fast-no-mean-' + k, 'ref', 'FEMCnonull', lambda d: {}, FAST, ARGS, (), 'MSECnonull', s)
        # over all the stages MinerFast starts a second time from the first block, on master too, and Miner does not
        moves = trajectory(a)[:len(trajectory(m))] if 'B' in k else trajectory(a)
        check(a.status == m.status == 0 and len(moves) > 4 and moves == trajectory(m),
              'MinerFast with USE_MEAN false needs no table of the mean and makes the moves of Miner%s, stages %s' % (' up to its second start' if 'B' in k else '', k), seen(a) + str(trajectory(a)) + str(trajectory(m)))
        print('OBSERVED master, MinerFast with USE_MEAN false, stages %s: %s; %d blocks in the trajectory, now %d' % (k, seen(b), len(trajectory(b)), len(trajectory(a))))


NAMES = sorted(list(C) + list(BINARY) + ['MAXTF', 'FEAT', 'INTER'])
PREFIX = 'expr_main_nulls_abs000_g3_6_e3_6_n4_'


def workspace(i, side, label, template, drop=()):
    # MAKflow of master knows a scale table only by its name of before issue 40; the values are the same
    scale = 'halfIQR' if side == 'new' else '0.5IQR'
    d = os.path.join(WORK, 'flow', '%s-%s' % (side, i))
    for s in ('level1.1', 'level5.1', 'level6.0', 'level6.1', 'level14.1'):
        os.makedirs(os.path.join(d, s))
    for t in (d, d + '/level1.1'):
        shutil.copy(os.path.join(F11, 'expr_main.txt'), t)
    for f in ('expr_main.Rdata', 'expr_main_geneids.txt', 'expr_main_expids.txt'):
        os.link(os.path.join(FIX, f), os.path.join(d, 'level1.1', f))
    for n in NAMES:
        if n not in drop:
            for t, name in (('median', 'median'), ('halfIQR', scale)):
                os.link(os.path.join(WORK, t + '.txt'), os.path.join(d, 'level5.1', PREFIX + n + '_' + name + '_full.txt'))
    for f in ('level6.1/expr_main_STARTS_abs0_I10_100_J10_50_RC.txt', 'level14.1/refinement_input.txt'):
        shutil.copy(os.path.join(F56, 'blocks_two.txt'), os.path.join(d, f))
    write(os.path.join(d, 'template.txt'), template)
    return d


def flow(i, side, label, template, drop=(), keep=False):
    """Levels 7 and 15 of MAKflow for one label: {level: (status, ERROR lines, number of the criterion, {path: table})}"""
    d = workspace(i, side, label, template, drop)
    result = {}
    for level, where in ((7, 'level7_iter1.1'), (15, 'level15.1')):
        low = label.lower()
        p = 'R = %s\nstart = %d\nstop = %d\ndata = expr_main.txt\ncrit = %s\nrefine = y\nrunminer_param = %s\n' % (JARS[side][1], level, level, label, os.path.join(d, 'template.txt'))
        for word, key, f in (('feat', 'feat', 'feat_main.txt'), ('maxtf', 'TF', 'tf_map.txt'), ('inter', 'inter', 'feat_main.txt')):
            if word in low:
                p += '%s = %s\n' % (key, os.path.join(F11, f))
        p += 'localpath = %s/\nworkspace = %s\nabs = 0,0,0\nimin = 3\nimax = 6\njmin = 3\njmax = 6\nnsamp = 4\nmaxnulljobs = 3\n' % (os.path.dirname(d), os.path.basename(d))
        write(os.path.join(d, 'flow%d.txt' % level), p)
        r = java(d, JARS[side][0], ['DataMining.MAKflow', '-parameters', 'flow%d.txt' % level, '-stdout', 'n'])
        os.rename(d + '/stdout.log', d + '/stdout%d.log' % level)
        os.rename(d + '/stderr.log', d + '/stderr%d.log' % level)
        written, crit, name = {}, None, None
        for base, _, fs in os.walk(os.path.join(d, where)):
            for f in sorted(fs):
                if f.endswith('parameters.txt') and name is None:
                    name = os.path.join(base, f)
                    for l in read(name).split('\n'):
                        m = re.match(r'((?:MEAN|SD)[A-Z]*_PATH) = ([^#]*?) *#', l)
                        if m and m.group(2):
                            written[m.group(1)] = os.path.basename(m.group(2)).replace(PREFIX, '').replace('_full.txt', '')
                        m = re.match(r'CRIT_TYPE_INDEX = (\d+)', l)
                        if m:
                            crit = int(m.group(1))
        errors = [l for l in r.out.split('\n') if l.startswith('ERROR: ') and 'account and/or partition' not in l]
        exception = re.search(r'Exception in thread.*', r.err)
        result[level] = (r.status, errors + ([exception.group(0)] if exception else []), crit, written, name)
    if not keep:
        shutil.rmtree(d + '/level5.1')
        shutil.rmtree(d + '/level1.1')
    return result


def expected(label):
    """The tables of a label, from its words alone."""
    want, words = {}, label.upper().split('_')
    for k, w in enumerate(words):
        if w == 'NONULL' or words[k + 1:k + 2] == ['NONULL']:
            continue
        base = {'INTERNONULL': 'INTER', 'FEATNONULL': 'FEAT'}.get(w, w)  # their tables go with the data file, as before
        keys = C[base][2:4] if base in C else BINARY.get(base) or {'MAXTF': ('MEANTF_PATH', 'SDTF_PATH'), 'FEAT': ('MEANFEAT_PATH', 'SDFEAT_PATH'), 'INTER': ('MEANINTERACT_PATH', 'SDINTERACT_PATH')}.get(base)
        if keys:
            want[keys[0]], want[keys[1]] = base + '_median', base + '_halfIQR'
    return want


def makflow():
    print('== 6. MAKflow: levels 7 and 15 name the same tables, for every label (issue 169) ==')
    plain = read(os.path.join(F11, 'params_main.template.txt')).replace('__OUTDIR__', WORK).replace('__FIXDIR__', F11).replace('__RMETHODS__', JARS['new'][1])
    keys = [k for v in C.values() for k in v[2:4]] + [k for v in BINARY.values() for k in v]
    # every path of a template that levels 7 and 15 write with an old value
    full = plain.replace('ANNOTATION_PATH =  #', 'ANNOTATION_PATH = old_annotation.txt #') + ''.join('\n%s = old_%s.txt #' % (k, k) for k in keys) + '\n'
    jobs = [POOL.submit(flow, i + 1, 'new', l, full) for i, l in enumerate(LABELS)]
    done = [j.result() for j in jobs]
    ends = [(l, r[k][:2]) for l, r in zip(LABELS, done) for k in (7, 15) if r[k][0] != 0 or r[k][2] != number(l)]
    check(not ends, 'all 232 labels: levels 7 and 15 end with status 0 and write a parameter file for the label', ends[:5])
    differ = [(l, r[7][3], r[15][3]) for l, r in zip(LABELS, done) if r[7][3] != r[15][3]]
    check(not differ, 'all 232 labels: the two levels name the same tables', differ[:3])
    wrong = [(l, k, r[k][3], expected(l)) for l, r in zip(LABELS, done) for k in (7, 15) if r[k][3] != expected(l)]
    check(not wrong, 'all 232 labels: every calibrated component has the table of its own name, and no path of the template is left', '%d, first %s' % (len(wrong), wrong[:2]))

    r = flow('spearman-alone', 'new', 'SPEARMAN', full, ('SPEARMANC',))
    want = {'MEANSPEAR_PATH': 'SPEARMAN_median', 'SDSPEAR_PATH': 'SPEARMAN_halfIQR'}
    check(r[7][0] == r[15][0] == 0 and r[7][3] == r[15][3] == want, 'SPEARMAN without tables of SPEARMANC: both levels take the tables of SPEARMAN', r)
    r = done[number('SPEARMAN') - 1]
    check(r[7][3] == r[15][3] == want, 'SPEARMAN with tables of SPEARMANC beside it: the same', r)
    for l, n in (('SPEARMAN', 'SPEARMAN'), ('MADR', 'MADR'), ('LARSRE', 'LARSRE'), ('MEDRMEAN', 'MEDRMEAN'), ('BinaryC', 'BINARYC'), ('MSEC_KENDALLC_FEMC', 'KENDALLC')):
        r = flow('missing-' + l, 'new', l, full, (n,))
        text = 'ERROR: The paths to the null files for the %s criteria are incorrect.' % n
        check(all(r[k][0] == 1 and r[k][4] is None and any(text in e for e in r[k][1]) for k in (7, 15)), l + ' without the tables of %s: both levels end with status 1 and name it' % n, r)

    # USE_MEAN: the levels before make no table of the mean for these criteria, so the template names its own
    own = {k: os.path.join(WORK, t + '.txt') for k, t in (('MEANMEAN_PATH', 'median'), ('SDMEAN_PATH', 'halfIQR'), ('MEANRMEAN_PATH', 'median'), ('SDRMEAN_PATH', 'halfIQR'), ('MEANCMEAN_PATH', 'median'), ('SDCMEAN_PATH', 'halfIQR'))}
    with_mean = full.replace('\nUSE_MEAN = false ', '\nUSE_MEAN = true ')
    for k, v in own.items():
        with_mean = with_mean.replace('\n%s = old_%s.txt #' % (k, k), '\n%s = %s #' % (k, v))
    for l, mean in (('MSEC_KENDALLC_FEMC', 'CMEAN'), ('MSER', 'RMEAN')):
        got = {}
        for side in ('new', 'ref'):
            w = flow('use-mean-' + l, side, l, with_mean, keep=True)
            for k in (7, 15):
                d = fresh('use-mean-%s-%d-%s' % (l, k, side))
                write(d + '/params.txt', re.sub(r'(?m)^OUTDIR = [^#]*#', 'OUTDIR = %s/ #' % d, read(w[k][4])))
                r = java(d, JARS[side][0], ['DataMining.RunMiner', '-param', 'params.txt', '-debug', '0'])
                got[side, k] = (r.status, w[k][3].get('MEAN%s_PATH' % mean), {f[f.index('RC_'):] if 'RC_' in f else f: re.sub(r'(?m)^#.*', '#', t) for f, t in outputs(d).items()})
        check(all(got['new', k][0] == 0 and got['new', k][1] == 'median.txt' and len(got['new', k][2]) == 3 and got['new', k] == got['ref', k] for k in (7, 15)),
              l + ' with USE_MEAN true and the tables of the mean in the template: both levels keep them, and the searches are those of master', {k: v[:2] + (sorted(v[2]),) for k, v in got.items()})

    print('== 7. Three small failures (issue 173) ==')
    r = flow('empty-path', 'new', 'MSEC_KENDALLC_FEMC', plain)
    check(r[15][0] == 0 and r[15][3] == expected('MSEC_KENDALLC_FEMC'), 'level 15 with a template that leaves paths empty ends with status 0 and writes its parameter file', r[15])
    r = done[number('BinaryC') - 1]
    check(r[7][3].get('SDBINARYC_PATH') == r[15][3].get('SDBINARYC_PATH') == 'BINARYC_halfIQR', 'the scale path of BINARYC is written under the name that is read', r)

    print('== 8. From MAKflow to the miner ==')
    for l in ('MSEC_KENDALLC_FEMC', 'SPEARMAN', 'SPEARMAN_nonull', 'SPEARMANC_nonull', 'SPEARMANR_nonull', 'MADR', 'MEDRMEAN', 'MEDCMEAN', 'Binary'):
        w = flow('to-miner-' + l, 'new', l, plain, keep=True)
        for k in (7, 15):
            d = fresh('from-flow-%s-%d' % (l, k))
            if w[k][4] is None:
                check(False, '%s: level %d wrote no parameter file' % (l, k), w[k])
                continue
            p = re.sub(r'(?m)^OUTDIR = [^#]*#', 'OUTDIR = %s/ #' % d, read(w[k][4]))
            write(d + '/params.txt', p)
            r = java(d, JARS['new'][0], ['DataMining.RunMiner', '-param', 'params.txt', '-debug', '0'])
            check(r.status == 0 and not r.failures and any(f.endswith('_toplist.txt') for f in files(d)), '%s: the miner ends its search with the parameter file of level %d' % (l, k), seen(r) + str(files(d)))


# TF, features and interactions: the word in the path names, the data, a criterion that is calibrated
# with the table and nothing else, and one that is nonull. TF has no nonull criterion: no label with MAXTF
# is one, and without MAXTF in its label a criterion does not include TF (issue 184).
OTHER = {'TF': ('TFTARGETMAP_PATH', 'tf_map.txt', 'MAXTF', None), 'feat': ('FEAT_DATA_PATH', 'feat_main.txt', 'feat', 'featnonull'),
         'inter': ('INTERACT_DATA_PATH', 'feat_main.txt', 'inter', 'internonull')}


def keys_of(word):
    return tuple('%s%s_PATH' % (k, {'inter': 'INTERACT'}.get(word, word.upper())) for k in ('MEAN', 'SD'))


def columns(directory, word, cells=None):
    """Good tables with one column, a line for each number of genes from 2 to 10; cells: {(0 or 1, genes): text}"""
    return {key: write(named(directory, key), ''.join((cells or {}).get((which, g), '%.4f' % (start + step * g)) + '\n' for g in range(2, 11)))
            for which, (key, start, step) in enumerate(zip(keys_of(word), (0.40, 0.10), (0.01, 0.004)))}


def with_data(*words):
    return tuple((OTHER[w][0] + ' =  #', OTHER[w][0] + ' = %s #' % os.path.join(F11, OTHER[w][1])) for w in words)


def unread(r, reason):
    left = [f for f in files(r.dir) if 'failed' not in f]
    return r.status == 1 and len(r.failures) == 1 and 'stage=reading the parameter file; ' in r.failure and reason in r.failure and not r.scores and not left


NO_FILE = 'reason=the parameter file params.txt cannot be read: no file that can be read'
ONE_BLOCK = 'INIT_BLOCKS = {1,2,3,4/1,2,3} #'


def round_one():
    MINER, FAST, ARGS = 'DataMining.RunMiner', 'Issue54FastRun', ['-param', 'params.txt', '-debug', '0']
    three, four = ['MSEC', 'KENDALLC', 'FEMC'], ['MSER', 'MSEC', 'KENDALLC', 'FEMC']
    top = lambda r: {f: t for f, t in outputs(r.dir).items() if 'failed' not in f}
    lower = (('RUN_SEQUENCE = sS ', 'RUN_SEQUENCE = s '),)

    print('== 9. A parameter file that cannot be read, and data without null tables (issue 176) ==')
    # In its upper-case stages master's MinerFast adds a raw mean (issue 171), so it is compared over the lower-case one
    for name, main in (('Miner', MINER), ('MinerFast', FAST)):
        s = with_data('feat') + (lower if name == 'MinerFast' else ())
        a = tool('feat-nonull-no-table-' + name, 'new', 'featnonull', lambda d: tables(d, four), main, ARGS, (), 'featnonull', s)
        b = tool('feat-nonull-table-' + name, 'ref', 'featnonull', lambda d: dict(tables(d, four), **columns(d, 'feat')), main, ARGS, (), 'featnonull', s)
        check(a.status == b.status == 0 and len(top(a)) == 3 and top(a) == top(b), name + ': featnonull with a feature matrix and no feature table makes the search that master makes with a table', seen(a) + str(files(a.dir)) + seen(b))
        for q, s in (('s', lower), ('sS', ()))[:1 if name == 'MinerFast' else 2]:
            a = tool('unused-%s-%d%s' % (q.lower(), len(q), name), 'new', 'MSEC_KENDALLC_FEMC', lambda d: tables(d, three), main, ARGS, (), 'MSECnonull', s + with_data('feat', 'inter'))
            b = tool('unused-%s-%d%s' % (q.lower(), len(q), name), 'ref', 'MSEC_KENDALLC_FEMC', lambda d: tables(d, three), main, ARGS, (), 'MSECnonull', s)
            check(a.status == b.status == 0 and len(top(a)) == 3 and top(a) == top(b), '%s, stages %s: feature and interaction data without tables change nothing for a criterion without them' % (name, q), seen(a) + seen(b))
    for word, crit in (('feat', 'MSEC_KENDALLC_FEMC_feat'), ('feat', 'feat'), ('TF', 'MSEC_KENDALLC_FEMC_MAXTF'), ('TF', 'MAXTF'), ('TF', 'KENDALL_FEM_MAXTF'), ('inter', 'inter'), ('inter', 'MSEC_FEMC_inter')):
        for which, key in enumerate(keys_of(word)):
            r = tool('no-table-%s-%s-%d' % (word, crit, which), 'new', crit, lambda d: without(dict(tables(d, four + ['KENDALL', 'FEM']), **columns(d, word)), key), MINER, ARGS, (), 'MSECnonull', with_data(word) + lower)
            check(loading(r, word, crit, key, '(not given)') and not top(r), '%s with %s data and without %s: status 1, component, criterion and path, no result' % (crit, word, key), seen(r) + str(files(r.dir)))
    r = probe('internonull-no-table', 'new', 'internonull', lambda d: {}, [], edits=with_data('inter'))
    check(r.status == 0 and 'READY' in r.out, 'internonull with interaction data and no table: the run starts', seen(r))
    r = tool('pre-feat', 'new', 'MSEC_KENDALLC_FEMC', lambda d: tables(d, three), MINER, ARGS, (), 'feat', with_data('feat'))
    check(r.status == 1 and 'the null table of feat for the preliminary criterion feat cannot be loaded: MEANFEAT_PATH = (not given)' in r.failure and not top(r), 'a preliminary criterion that is calibrated with the feature table: refused in the same way', seen(r))
    SB = ('DataMining.util.ScoreBlocks', ['-bic', 'blocks_trajectory.txt', '-param', 'params.txt', '-crits', 'KENDALLC'], ('blocks_trajectory.txt',))
    LM = ('DataMining.ListMergeMembers', ['-dir', 'blocks_groups.txt', '-crit', 'FEMC', '-param', 'params.txt', '-out', 'merged.txt'], ('blocks_groups.txt',))
    for name, (main, args, inputs) in (('RunMiner', (MINER, ARGS, ())), ('MinerFast', (FAST, ARGS, ())), ('ScoreBlocks', SB), ('ListMergeMembers', LM)):
        r = tool('number-' + name, 'new', 'MSEC_KENDALLC_FEMC', lambda d: tables(d, four), main, args, inputs, 'MSECnonull', (('IMAX = 10 ', 'IMAX = ten '),) + (lower if name != 'MinerFast' else ()))
        check(unread(r, 'line 24, IMAX = ten ') and 'For input string: "ten"' in r.failure and 'Failed to load parameter file, exiting.' in r.out,
              name + ' with a number that cannot be read: status 1, one message with the line, no result', seen(r) + str(files(r.dir)))
    r = tool('percent', 'new', 'MSEC_KENDALLC_FEMC', lambda d: dict(tables(d, four), PERCENT_ALLOWED_MISSING_IN_BLOCK='some'), MINER, ARGS, (), 'MSECnonull')
    check(unread(r, 'PERCENT_ALLOWED_MISSING_IN_BLOCK = some'), 'the same for a number whose default was used without a stop', seen(r))
    for word in OTHER:
        r = tool('no-data-' + word, 'new', 'MSEC_KENDALLC_FEMC', lambda d: dict(tables(d, four), **columns(d, word)), MINER, ARGS, (), 'MSECnonull')
        check(unread(r, 'null tables of %s are given, and no data: %s = (not given)' % (word, OTHER[word][0])), 'tables of %s without the data: status 1 and the name that is missing' % word, seen(r))
    for name, (main, args, inputs) in (('RunMiner', (MINER, ARGS, ())), ('RunMinerFast', ('DataMining.RunMinerFast', ARGS, ())), ('ScoreBlocks', SB),
                                       ('RunMiner with a block', ('Issue24Reader', ['RunMiner', 'params.txt'], ())), ('RunMinerFast with a block', ('Issue24Reader', ['RunMinerFast', 'params.txt'], ()))):
        d = fresh('no-file-' + name.replace(' ', '-'))
        for f in inputs:
            shutil.copy(os.path.join(F56, f), d)
        r = java(d, JARS['new'][0], [main] + args)
        check(unread(r, NO_FILE), name + ' without the parameter file: status 1, the failure line, no result', seen(r))
    lines = 'INIT_BLOCKS = { #\n1,2,3,4/1,2,3\n%s\n}'
    a, b = (tool('blocks-in-lines', s, 'MSECnonull', lambda d: {}, MINER, ARGS, (), 'MSECnonull', ((ONE_BLOCK, lines % '1,2,3/1,2,3'),)) for s in ('new', 'ref'))
    check(a.status == b.status == 0 and len(top(a)) == 3 and top(a) == top(b), 'INIT_BLOCKS over several lines: the search of master', seen(a) + seen(b))
    r = tool('blocks-bad-line', 'new', 'MSECnonull', lambda d: {}, MINER, ARGS, (), 'MSECnonull', ((ONE_BLOCK, lines % '1,bad/1,2'),))
    check(unread(r, 'cannot be read: line 15, 1,bad/1,2: '), 'a word in the second line of INIT_BLOCKS: the message names that line', seen(r))
    d = fresh('two-files')
    parameters(d, 'new', 'MSECnonull', {}, edits=(('IMAX = 10 ', 'IMAX = ten '),))
    r = java(d, JARS['new'][0], ['Issue24Reader', 'twice', 'params.txt', 'gone.txt'])
    check('REFUSED ' in r.out and unread(r, NO_FILE.replace('params', 'gone')), 'one object that reads a bad file and then one that is not there: the message names no line of the first', seen(r))

    print('== 10. The tools load the tables of their own criterion only (issue 177) ==')
    PAIRS = ('DataMining.util.ScoreMergedPairs', ['overlap_pairs.txt', 'blocks_pairs.txt', os.path.join(F11, 'expr_main.txt'), 'params.txt'], ('overlap_pairs.txt', 'blocks_pairs.txt'))
    PRE = ('DataMining.ListMergeMembersPreComputed',) + LM[1:]
    TREE = ('DataMining.TreeMergeMembers', ['tree_levels.txt', 'blocks_groups.txt', 'treeout', 'FEMC', 'params.txt', '0.001'], ('tree_levels.txt', 'blocks_groups.txt'))
    # name: how it is started, its own criterion and components, whether it ends by itself
    tools = {'ScoreBlocks': (SB, 'KENDALLC', ['KENDALLC'], True), 'ScoreMergedPairs': (PAIRS, 'MSEC_KENDALLC_FEMC', three, False), 'ListMergeMembers': (LM, 'FEMC', ['FEMC'], True),
             'ListMergeMembersPreComputed': (PRE, 'FEMC', ['FEMC'], True), 'TreeMergeMembers': (TREE, 'FEMC', ['FEMC'], False)}
    CASES = (('own', None, None, ()), ('other', 'MSER', 'MSECnonull', ()), ('other-pre', 'MSECnonull', 'MSER', ()), ('tf', 'MSECnonull', 'MSECnonull', with_data('TF')),
             ('mean', 'MSECnonull', 'MSECnonull', (('USE_MEAN = false ', 'USE_MEAN = true '),)))
    jobs = {}
    for name, ((main, args, inputs), own, parts, ends) in tools.items():
        for side in ('new', 'ref'):
            for what, crit, pre, edits in CASES:
                jobs[name, what, side] = POOL.submit(tool, '%s-%s' % (name, what), side, crit or own, lambda d, parts=parts: tables(d, parts), main, args, inputs, pre or own, edits, 150 if ends else 25)
        jobs[name, 'none', 'new'] = POOL.submit(tool, name + '-none', 'new', 'MSER', lambda d: tables(d, ['MSER']), main, args, inputs, 'MSER', (), 150 if ends else 25)
    for name, (_, own, parts, ends) in tools.items():
        good = jobs[name, 'own', 'ref'].result()
        ended = 0 if ends else 'stopped by the test'
        check(good.status == ended and top(good), name + ': master with a parameter file for its own criterion gives results to compare with', seen(good) + str(files(good.dir)))
        for what, crit, pre, _ in CASES:
            r = jobs[name, what, 'new'].result()
            check(r.status == ended and not r.failures and top(r) == top(good), '%s, criterion %s and preliminary criterion %s in the file%s: the results of its own criterion, as on master' % (
                name, crit or own, pre or own, {'tf': ', with a TF map and no TF table', 'mean': ', USE_MEAN true and no table of the mean'}.get(what, '')), seen(r) + str(files(r.dir)))
            if what != 'own':
                q = jobs[name, what, 'ref'].result()
                print('OBSERVED master, %s, %s: status %s, %s' % (name, what, q.status, 'the same results' if top(q) == top(good) else 'other results' if top(q) else 'no results'))
        r = jobs[name, 'none', 'new'].result()
        check(loading(r, parts[0], own, C[parts[0]][2], '(not given)') and not top(r), name + ' without the table of its own criterion, and with that of the file: status 1, and the message names its own', seen(r) + str(files(r.dir)))

    print('== 11. TF, feature and interaction tables (issue 178) ==')
    for word, (_, _, crit, nonull) in OTHER.items():
        mean, sd = keys_of(word)
        for what, make in (('gone', lambda d: os.path.join(d, 'no-such-file.txt')), ('without a number', lambda d: write(os.path.join(d, 'garbage.txt'), 'no\nnumber\n')), ('a directory', lambda d: d)):
            for key in (mean, sd):
                r = probe('%s-%s-%s' % (word, what.replace(' ', '-'), key), 'new', crit, lambda d: dict(columns(d, word), **{key: make(d)}), [B43], edits=with_data(word))
                check(loading(r, word, crit, key, make(r.dir)), '%s: %s %s is refused at the start' % (word, key, what), seen(r))
            if nonull:
                r = probe('%s-nonull-%s' % (word, what.replace(' ', '-')), 'new', nonull, lambda d: dict(columns(d, word), **{mean: make(d), sd: make(d)}), [], edits=with_data(word))
                check(r.status == 0 and 'READY' in r.out, '%s: tables %s do not stop the start' % (nonull, what), seen(r))
                r = probe('%s-unused-%s' % (word, what.replace(' ', '-')), 'new', 'FEMC', lambda d: dict(tables(d, ['FEMC']), **{mean: make(d), sd: make(d)}), [B43], edits=with_data(word))
                check(r.status == 0 and len(r.scores) == 1, '%s: tables %s do not stop a criterion that does not use them' % (word, what), seen(r))
        for what, which, cell in (('NaN median', 0, 'NaN'), ('no median', 0, 'NA'), ('NaN scale', 1, 'NaN'), ('infinite scale', 1, 'Infinity'), ('zero scale', 1, '0'), ('negative scale', 1, '-0.1')):
            r = probe('%s-cell-%s' % (word, what.replace(' ', '-')), 'new', crit, lambda d: columns(d, word, {(which, 5): cell}), [B53], edits=with_data(word))
            check(r.status == 1 and not r.scores and re.search(r'no calibration for %s in the criterion %s at 5 genes: ' % (word, crit), r.failure) and 'covers 2 to 10 genes' in r.failure and WAY_OUT in r.failure,
                  '%s, %s: the message names the component, the number of genes and the range' % (word, what), seen(r))
    for word, crit in (('feat', 'feat'), ('feat', 'MSEC_KENDALLC_FEMC_feat'), ('TF', 'MAXTF'), ('TF', 'KENDALL_FEM_MAXTF'), ('TF', 'MSEC_KENDALLC_FEMC_MAXTF')):
        good = lambda d: dict(tables(d, four + ['KENDALL', 'FEM']), **columns(d, word))
        for name, main in (('Miner', MINER), ('MinerFast', FAST)):
            a, b = (tool('complete-%s-%s-%s' % (word, crit, name), s, crit, good, main, ARGS, (), crit, with_data(word) + (lower if name == 'MinerFast' else ())) for s in ('new', 'ref'))
            check(a.status == b.status == 0 and len(top(a)) == 3 and top(a) == top(b), '%s, %s with %s data and complete tables: the search of master' % (name, crit, word), seen(a) + seen(b))
        r = tool('hole-%s-%s' % (word, crit), 'new', crit, lambda d: dict(tables(d, four + ['KENDALL', 'FEM']), **columns(d, word, {(1, g): '0' for g in (3, 5, 6)})), MINER, ARGS, (), crit, with_data(word))
        check(r.status == 1 and len(r.failures) == 1 and 'no calibration for %s in the criterion %s at ' % (word, crit) in r.failure and not top(r), '%s with %s data: a search that meets a scale of zero ends with the calibration message and no result' % (crit, word), seen(r) + str(files(r.dir)))

    print('== 12. Small things (issue 180) ==')
    for what, crit in (('nonull', 'MSECnonull'), ('calibrated', 'MSEC')):
        d = fresh('locked-' + what)
        parameters(d, 'new', crit, tables(d, ['MSEC'], {('MSEC', 1): {(5, 3): '0'}}))
        r = java(d, JARS['new'][0], ['Issue24Probe', d + '/params.txt', B43, B53], ['-Dissue24.criterion=full', '-Dissue24.lock=nullMSEData'])
        check(r.status == 1 and len(r.scores) == 1 and 'reason=could not clear nullMSEData in R; ' in r.failure, 'R cannot clear the pair of the block before, %s criterion: the score stops' % what, seen(r))
    for name, main in (('Miner', MINER), ('MinerFast', FAST)):
        for crit, need, pre in (('MEDCMEANnonull', [], 'MSECnonull'), ('MEDCMEAN', ['MEDCMEAN'], 'MSECnonull'), ('MEDRMEAN', ['MEDRMEAN'], 'MSERnonull')):
            a, b = (tool('mean-%s-%s' % (crit, name), s, crit, lambda d: tables(d, need), main, ARGS, (), pre, (('RUN_SEQUENCE = sS ', 'RUN_SEQUENCE = sSBNM '),)) for s in ('new', 'ref'))
            check(a.status == 0 and a.status == b.status and top(a) == top(b), '%s: %s with the preliminary criterion %s, which has no mean: the search of master' % (name, crit, pre), seen(a) + str(files(a.dir)) + seen(b) + str(files(b.dir)))

    print('== 13. A criterion with TF, features or interactions, and no data for it (issue 185) ==')
    joined = 'MSEC_KENDALLC_FEMC'
    # since issue 184 the message names the map that is missing, and the miners are refused too
    def no_map(r, criterion):
        return (r.status == 1 and len(r.failures) == 1 and not r.scores and not top(r) and 'stage=loading the null tables; ' in r.failure
                and 'the criterion %s is asked for with MAXTF, and there is no TF map: TFTARGETMAP_PATH = (not given)' % criterion in r.failure)
    for name in ('ScoreBlocks', 'ListMergeMembers', 'ListMergeMembersPreComputed', 'TreeMergeMembers'):
        (main, args, inputs), own, _, _ = tools[name]
        r = tool('no-map-' + name, 'new', 'MSECnonull', lambda d: tables(d, three), main, [joined + '_MAXTF' if x == own else x for x in args], inputs, 'MSECnonull', (), 25)
        check(no_map(r, joined), name + ' with a MAXTF criterion and no TF map: status 1, no result', seen(r) + str(files(r.dir)))
    for name, main in (('Miner', MINER), ('MinerFast', FAST)):
        a, b = (tool('no-map-' + name, s, joined + '_MAXTF', lambda d: tables(d, three), main, ARGS, (), 'MSECnonull', lower if name == 'MinerFast' else ()) for s in ('new', 'ref'))
        check(no_map(a, joined + '_MAXTF'), name + ' with a MAXTF criterion and no TF map: status 1, no result', seen(a) + str(files(a.dir)))
        print('OBSERVED master, %s with a MAXTF criterion and no TF map: %s' % (name, seen(b)))
    for word, crit in (('feat', 'feat'), ('feat', joined + '_feat'), ('inter', 'inter')):
        r = tool('no-data-for-' + crit, 'new', crit, lambda d: tables(d, three), MINER, ARGS, (), 'MSECnonull')
        check(loading(r, word, crit, keys_of(word)[0], '(not given)') and not top(r), '%s without %s data and tables: status 1, no result' % (crit, word), seen(r) + str(files(r.dir)))


def main():
    global LABELS
    r = java(fresh('names'), JARS['new'][0], ['Issue24Labels'])
    LABELS = [l.split(' ')[2] for l in r.out.split('\n') if l.startswith('LABEL ')][::2]
    for t, a in (('median', 0.4), ('halfIQR', 0.1)):
        table(os.path.join(WORK, t + '.txt'), a, 0.01, genes=4, experiments=4)
    components()
    joined()
    labels()
    miners()
    makflow()
    round_one()
    print('ISSUE24 CALIBRATION TOTAL pass=%d fail=%d' % (passed, failed), flush=True)
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
