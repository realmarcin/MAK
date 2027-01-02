#!/usr/bin/env python3
# Date: 2027-01-02
# Issue: realmarcin/MAK #222 (every null table is read from its own first block sizes) and #223 (3 is
#        the default for the smallest block size). The stop for a zero in an averaged scale table
#        (#228) is tested with the smoothing, in issue219_null_smoothing.
# Purpose: The tests that issue222_run_tests.sh starts. Every case is a run of a MAK class in a JVM of
#          its own, with real R and the Miner.R under test. The helpers are those of issue 24.
# Inputs:  environment variables ISSUE24_*, set by the runner; ISSUE24_JOBS, the number of runs at a
#          time (default 3).
# Outputs: standard output: PASS, FAIL and OBSERVED lines and a total; ISSUE24_WORK/ with a directory per case.
# Usage:   through issue222_run_tests.sh
import glob
import math
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'issue24_missing_calibration'))
import issue24_calibration_tests as t
from issue24_calibration_tests import check, read, seen, write

J = 'MSEC_KENDALLC_FEMC'
THREE = ['MSEC', 'KENDALLC', 'FEMC']
MINER, FAST, ARGS = 'DataMining.RunMiner', 'Issue54FastRun', ['-param', 'params.txt', '-debug', '0']
BLOCKS = [t.B43, t.B34, t.B53, t.BIG]
SEED = '759820'  # the first of MINER_STATIC.RANDOM_SEEDS, in the names of the parameter files
NO_MIN = (('IMIN = 2 ', 'IMIN = '), ('JMIN = 2 ', 'JMIN = '))


def mins(genes, experiments=None):
    return (('IMIN = 2 ', 'IMIN = %d ' % genes), ('JMIN = 2 ', 'JMIN = %d ' % (experiments or genes)))


def sized(paths, sizes='g2_10_e2_8'):
    """The same tables under names with these sizes, as MAKflow writes them"""
    new = {}
    for key, path in paths.items():
        new[key] = os.path.join(os.path.dirname(path), 'fx_nulls_abs000_%s_n4_%s' % (sizes, os.path.basename(path)))
        os.rename(path, new[key])
    return new


def good(names=THREE, sizes: object = 'g2_10_e2_8', feat=False, **more: object):
    """A maker of tables from 2 genes and 2 experiments; sizes: those in the names, or None for names without; more: other parameters"""
    def make(d):
        paths = dict(t.tables(d, names), **(t.columns(d, 'feat') if feat else {}))
        return dict(sized(paths, sizes) if sizes else paths, **more)
    return make


def starting(g, e, sizes=None):
    """Tables of MSEC alone that start at g genes and e experiments and end at 10 and 8"""
    def make(d):
        paths = {k: t.table(t.named(d, k), a, 0.002, first=(g, e), genes=11 - g, experiments=9 - e) for k, a in (('MEANMSEC_PATH', 0.4), ('SDMSEC_PATH', 0.1))}
        return sized(paths, sizes) if sizes else paths
    return make


def sources(r):
    return [l for l in r.out.split('\n') if l.startswith('the null tables start at ')]


def refused(r, *words):
    """The run ended while it loaded the tables, with one message that has all the words, and scored nothing"""
    return (r.status == 1 and len(r.failures) == 1 and not r.scores and 'READY' not in r.out and 'stage=loading the null tables; ' in r.failure
            and all(w in r.failure for w in words) and not [f for f in t.files(r.dir) if f.endswith('_toplist.txt')])


def top(r):
    return {f: x for f, x in t.outputs(r.dir).items() if 'failed' not in f}


def scored(name, side, criterion, paths_of, blocks, which='full', edits=()):
    """As t.probe, with the feature matrix: without it a criterion with features scores the others only"""
    d = t.fresh(name + '-' + side)
    return t.java(d, t.JARS[side][0], ['Issue40Probe', 'score', t.parameters(d, side, criterion, paths_of(d), edits=edits), which] + blocks)


def submit(f, *a, **k):
    return t.POOL.submit(f, *a, **k)


def same_block():
    print('== 1. The same block has the same score for every smallest size (issue 222) ==')
    feat = t.with_data('feat')
    cases = {'full criterion': (J, good(), 'full', ()), 'preliminary criterion': (J, good(), 'pre', ()), 'with a table of one column': (J + '_feat', good(feat=True), 'full', feat),
             'a table of one column alone': ('feat', good([], feat=True), 'full', feat)}
    jobs = {(c, m): submit(scored, 'same-%s-%d' % (c.replace(' ', '-'), m), 'new', crit, paths, BLOCKS, which, edits=mins(m) + ed)
            for c, (crit, paths, which, ed) in cases.items() for m in (2, 3, 20)}
    refs = {c: submit(scored, 'same-%s' % c.replace(' ', '-'), 'ref', crit, paths, BLOCKS, which, edits=ed) for c, (crit, paths, which, ed) in cases.items()}
    for c in cases:
        two, ref = jobs[c, 2].result(), refs[c].result()
        check(two.status == 0 and len(two.scores) == 4 and two.scores == ref.scores, '%s: with 2 and 2, four blocks have the scores of master to the last bit' % c, seen(two) + seen(ref))
        for m in (3, 20):
            r = jobs[c, m].result()
            check(r.status == 0 and len(r.scores) == 4 and r.scores == two.scores, '%s: with %d and %d, the same tables give the same scores' % (c, m, m), seen(r) + str(r.scores[:1]) + str(two.scores[:1]))
    r = jobs['full criterion', 20].result()
    bad = []
    for (block, calibrated, raw), (g, e) in zip(r.scores, ((4, 3), (3, 4))):
        for n in THREE:
            (m, s), slot = t.pair(n, g, e), t.C[n][4]
            if abs(t.numbers(calibrated)[slot] - (0.5 + math.atan((t.numbers(raw)[slot] - m) / s) / math.pi)) > 1e-12:
                bad.append((block, n))
    check(len(r.scores) == 4 and not bad, 'with 20 and 20: the calibrated values are those of the cells for the sizes of the block', bad or seen(r))
    # only one of the two sizes
    for what, ed in (('IMIN 3, JMIN 2', mins(3, 2)), ('IMIN 2, JMIN 3', mins(2, 3))):
        r = scored('one-' + what.replace(', ', '-').replace(' ', ''), 'new', J, good(), BLOCKS, edits=ed)
        check(r.status == 0 and r.scores == jobs['full criterion', 2].result().scores and r.scores, '%s: the same scores' % what, seen(r))
    # the tools that load the tables after the smallest sizes are raised
    args = ['-bic', 'blocks_trajectory.txt', '-param', 'params.txt', '-crits', 'KENDALLC']
    runs = {(k, side): submit(t.tool, 'tool-%s' % k, side, J, good(sizes=s, names=['KENDALLC']), 'DataMining.util.ScoreBlocks', args, ('blocks_trajectory.txt',), 'MSECnonull', ed)
            for k, s, ed in (('two', None, ()), ('twenty', 'g2_10_e2_8', mins(20)), ('none', None, NO_MIN)) for side in ('new', 'ref')}
    runs = {k: j.result() for k, j in runs.items()}
    a = runs['two', 'new']
    check(a.status == 0 and top(a) and top(a) == top(runs['two', 'ref']), 'ScoreBlocks with 2 and 2, tables without sizes in the name: the results of master', seen(a) + str(t.files(a.dir)))
    for k, what in (('twenty', 'with 20 and 20, tables with sizes in the name'), ('none', 'with no IMIN and JMIN, tables without sizes in the name, which start at 2 as on master')):
        r = runs[k, 'new']
        check(r.status == 0 and top(r) and top(r) == top(a), 'ScoreBlocks %s: the same results' % what, seen(r) + str(t.files(r.dir)))


def order():
    print('== 2. Where the first sizes of a table come from ==')
    base = t.probe('order-base', 'ref', J, good(sizes=None), BLOCKS).scores
    two = {'NULL_IMIN': 2, 'NULL_JMIN': 2}
    cases = {'NULL_IMIN and NULL_JMIN, before IMIN and JMIN': (good(sizes=None, **two), mins(3), 'from NULL_IMIN', 'from NULL_JMIN'),
             'NULL_IMIN and NULL_JMIN, which agree with the name': (good(**two), mins(3), 'from NULL_IMIN', 'from NULL_JMIN'),
             'the name, before IMIN and JMIN': (good(), mins(3), 'from the file name', 'from the file name'),
             'NULL_IMIN and the name': (good(NULL_IMIN=2), mins(3), 'from NULL_IMIN', 'from the file name'),
             'IMIN and JMIN, when there is nothing else': (good(sizes=None), (), 'from IMIN', 'from JMIN'),
             'none of them': (good(sizes=None), NO_MIN, 'IMIN is not given', 'JMIN is not given'),
             'the last sizes in the name, because those of the data come first': (good(sizes='g5_6_e7_9_y_g2_10_e2_8'), mins(3), 'from the file name', 'from the file name')}
    jobs = {c: submit(t.probe, 'order-%d' % i, 'new', J, paths, BLOCKS, edits=ed) for i, (c, (paths, ed, _, _)) in enumerate(cases.items())}
    for c, (_, _, genes, experiments) in cases.items():
        r = jobs[c].result()
        want = 'the null tables start at 2 genes (%s) and 2 experiments (%s): MSEC, FEMC, KENDALLC' % (genes, experiments)
        check(r.status == 0 and len(base) == 4 and r.scores == base, '%s: the tables are read from 2 and 2' % c, seen(r))
        check(sources(r) == [want], '%s: one line says so' % c, sources(r))
    # a table from 1 gene and 1 experiment; the search still goes to 2 and no lower
    r = t.probe('order-one', 'new', 'MSEC', lambda d: {k: t.table(t.named(d, k), a, 0.002, first=(1, 1), genes=10, experiments=8) for k, a in (('MEANMSEC_PATH', 0.4), ('SDMSEC_PATH', 0.1))}, [t.B43], edits=mins(1))
    want = 0.5 + math.atan((t.numbers(r.scores[0][2])[1] - t.value(0.4, 0.002, 4, 3, (1, 1))) / t.value(0.1, 0.002, 4, 3, (1, 1))) / math.pi if r.scores else None
    check(want is not None and abs(t.numbers(r.scores[0][1])[1] - want) < 1e-12 and 'setIAndJMinAndMaxBounds a/f 2\t2\t' in r.out, 'IMIN and JMIN of 1: the tables are read from 1, as the file says, and the smallest sizes are raised to 2', seen(r))
    # each table by its own name
    def mixed(d):
        p = t.tables(d, ['MSEC'])
        q = {k: t.table(t.named(d, k), a, 0.002, first=(3, 3), genes=8, experiments=6) for k, a in (('MEANKENDC_PATH', 0.3), ('SDKENDALLC_PATH', 0.1))}
        return dict(sized(p), **sized(q, 'g3_10_e3_8'))
    r = t.probe('order-mixed', 'new', 'MSEC_KENDALLC', mixed, [t.B43], edits=mins(3))
    want = {}
    if r.scores:
        raw = t.numbers(r.scores[0][2])
        want = {'MSEC': (raw[1], t.pair('MSEC', 4, 3)), 'KENDALLC': (raw[3], (t.value(0.3, 0.002, 4, 3, (3, 3)), t.value(0.1, 0.002, 4, 3, (3, 3))))}
    check(r.scores and all(abs(t.numbers(r.scores[0][1])[t.C[n][4]] - (0.5 + math.atan((x - m) / s) / math.pi)) < 1e-12 for n, (x, (m, s)) in want.items()) and len(sources(r)) == 1
          and '2 genes (from the file name) and 2 experiments (from the file name): MSEC; 3 genes (from the file name) and 3 experiments (from the file name): KENDALLC' in sources(r)[0],
          'tables that start at other sizes in one run: each is read from its own, and the line names both', seen(r) + str(sources(r)))
    # the table of the median and that of the scale of one component
    for m, s in ((2, 3), (3, 2)):
        def apart(d):
            return {k: v for k, f, a in (('MEANMSEC_PATH', m, 0.4), ('SDMSEC_PATH', s, 0.1))
                    for k, v in sized({k: t.table(t.named(d, k), a, 0.002, first=(f, f), genes=11 - f, experiments=9 - f)}, 'g%d_10_e%d_8' % (f, f)).items()}
        r = t.probe('order-apart-%d' % m, 'new', 'MSEC', apart, BLOCKS[:3:2], edits=mins(3))
        sizes = ((4, 3), (5, 3))
        bad = [g for (block, calibrated, raw), (g, e) in zip(r.scores, sizes)
               if abs(t.numbers(calibrated)[1] - (0.5 + math.atan((t.numbers(raw)[1] - t.value(0.4, 0.002, g, e, (m, m))) / t.value(0.1, 0.002, g, e, (s, s))) / math.pi)) > 1e-12]
        check(r.status == 0 and len(r.scores) == 2 and not bad, 'the median table of MSEC starts at %d and its scale table at %d: each is read from its own first size' % (m, s), seen(r) + str(bad) + str(r.scores))


def stops():
    print('== 3. Stops while the tables are loaded ==')
    feat = t.with_data('feat')
    probes = {
        'NULL_IMIN contradicts the name': (J, good(NULL_IMIN=3), (), ('MSEC', 'NULL_IMIN = 3', 'starts at 2 genes', '_g2_10_e2_8_', 'MEANMSEC_PATH = ')),
        'NULL_JMIN contradicts the name': (J, good(NULL_JMIN=3), (), ('MSEC', 'NULL_JMIN = 3', 'starts at 2 experiments', 'MEANMSEC_PATH = ')),
        'NULL_IMIN contradicts the name of a table of one column': ('feat', good([], feat=True, NULL_IMIN=3), feat, ('feat', 'NULL_IMIN = 3', 'MEANFEAT_PATH = ')),
        'the name has fewer genes than the table': (J, good(sizes='g2_9_e2_8'), (), ('MSEC', 'MEANMSEC_PATH = ', '2 to 9 genes', '8 columns', 'has 9')),
        'the name has more experiments than the table': (J, good(sizes='g2_10_e2_9'), (), ('MSEC', 'MEANMSEC_PATH = ', '2 to 9 experiments', '8 rows', 'has 7')),
        'the name starts one later than the table': (J, good(sizes='g3_10_e2_8'), mins(3), ('MSEC', '3 to 10 genes', '8 columns', 'has 9')),
        'the name of a table of one column does not fit': ('feat', good([], sizes='g2_9_e2_8', feat=True), feat, ('feat', 'MEANFEAT_PATH = ', '2 to 9 genes', '8 rows', 'has 9')),
        'a first size of 0': (J, good(sizes=None, NULL_IMIN=0), (), ('NULL_IMIN = 0',)),
    }
    jobs = {c: submit(t.probe, 'stop-%d' % i, 'new', crit, paths, [t.B43], edits=ed) for i, (c, (crit, paths, ed, _)) in enumerate(probes.items())}
    pre = submit(t.probe, 'stop-pre', 'new', 'FEMC', lambda d: dict(sized(t.tables(d, ['FEMC'])), **sized(t.tables(d, ['MSEC']), 'g2_9_e2_8')), [t.B43], pre='MSEC')
    for c, (_, _, _, words) in probes.items():
        r = jobs[c].result()
        check(refused(r, *words), '%s: the run stops, with the table and its path' % c, seen(r))
    check(refused(pre.result(), 'MSEC', 'for the preliminary criterion MSEC', 'MEANMSEC_PATH = '), 'a table of the preliminary criterion whose name does not fit: the same', seen(pre.result()))
    above = {'starts above IMIN': (starting(4, 2), (4, 2), ('IMIN = 3', '4 genes')), 'starts above JMIN': (starting(3, 4), (3, 4), ('JMIN = 3', '4 experiments'))}
    jobs = {}
    for main, name in ((MINER, 'RunMiner'), (FAST, 'MinerFast')):
        for c, (paths, (g, e), _) in above.items():
            with_first = lambda d, p=paths, g=g, e=e: dict(p(d), NULL_IMIN=g, NULL_JMIN=e)
            jobs[name, c] = submit(t.tool, 'above-%s-%s' % (name, c.split()[-1]), 'new', 'MSEC', with_first, main, ARGS, (), 'MSECnonull', mins(3))
        jobs[name, 'name'] = submit(t.tool, 'above-%s-name' % name, 'new', 'MSEC', starting(4, 4, 'g4_10_e4_8'), main, ARGS, (), 'MSECnonull', NO_MIN)
    for (name, c), j in jobs.items():
        words = above[c][2] if c in above else ('IMIN = 3', '4 genes')
        what = 'a table that %s' % c if c in above else 'a table from 4 and 4 by its name, and no IMIN and JMIN'
        check(refused(j.result(), 'MSEC', 'MEANMSEC_PATH = ', *words) and not top(j.result()), '%s, %s: the search stops before it starts' % (name, what), seen(j.result()))
    # a tool that only scores given blocks
    r = t.probe('above-score', 'new', 'MSEC', starting(4, 4, 'g4_10_e4_8'), ['1,2,3,4/1,2,3,5', t.B43])
    check(r.status == 1 and len(r.scores) == 1 and 'no calibration for MSEC in the criterion MSEC at 4 genes and 3 experiments: ' in r.failure and 'covers 4 to 10 genes and 4 to 8 experiments' in r.failure,
          'the same table and given blocks: one inside it is scored, one below it stops, and the message names the range of the table', seen(r))
    r = t.probe('above-score-feat', 'new', 'feat', lambda d: sized({k: write(t.named(d, k), ''.join('%.2f\n' % (a + g / 100) for g in range(4, 11))) for k, a in zip(t.keys_of('feat'), (0.4, 0.1))}, 'g4_10_e4_8'), [t.B34], edits=feat)
    check(r.status == 1 and not r.scores and 'covers 4 to 10 genes' in r.failure, 'the same with a table of one column', seen(r))
    # criteria without calibration
    none = {'a name that does not fit': good(sizes='g2_9_e2_9'), 'NULL_IMIN against the name': good(NULL_IMIN=3, NULL_JMIN=7), 'tables that start above': starting(5, 5, 'g5_10_e5_8')}
    jobs = {(c, m): submit(t.tool, 'nonull-%s-%d' % (c.replace(' ', '-'), m == MINER), 'new', 'MSECnonull', p, m, ARGS, (), 'MSECnonull') for c, p in none.items() for m in (MINER, FAST)}
    for (c, m), j in jobs.items():
        check(j.result().status == 0 and len(top(j.result())) == 3, '%s, a criterion without calibration, %s: the search is made' % ('Miner' if m == MINER else 'MinerFast', c), seen(j.result()))
    for c, p in none.items():
        r = t.tool('nonull-two-' + c.replace(' ', '-'), 'new', 'MSECnonull', p, MINER, ARGS, (), 'KENDALLCnonull')
        check(r.status == 0 and len(top(r)) == 3, 'Miner, two other criteria without calibration, %s: the search is made' % c, seen(r))


WARNING = 'WARNING: the smallest block size is 2'


def moves(r):
    """The sizes of the blocks in the trajectory"""
    return [tuple(len(x.split(',')) for x in l.split('\t')[2].split('/')) for f, x in top(r).items() if f.endswith('_toplist.txt') for l in x.split('\n')[1:] if l]


def smallest():
    print('== 4. The smallest block size (issue 223) ==')
    runs = {(k, main): submit(t.tool, 'smallest-%s-%d' % (k, main == MINER), 'new', c, good(THREE, sizes=s), main, ARGS, (), 'MSECnonull', ed)
            for k, c, s, ed in (('none', J, 'g2_10_e2_8', NO_MIN), ('two', J, 'g2_10_e2_8', ()), ('one', J, 'g2_10_e2_8', mins(1)), ('three', J, 'g2_10_e2_8', mins(3)), ('msec', 'MSEC', 'g2_10_e2_8', ())) for main in (MINER, FAST)}
    runs = {k: j.result() for k, j in runs.items()}
    bounds = lambda r: re.findall(r'setIAndJMinAndMaxBounds a/f (\d+)\t(\d+)\t', r.out)
    for main, name in ((MINER, 'Miner'), (FAST, 'MinerFast')):
        for k, want, warned in (('none', '3', 0), ('two', '2', 1), ('one', '2', 1), ('three', '3', 0), ('msec', '2', 0)):
            r = runs[k, main]
            what = {'none': 'no IMIN and JMIN', 'two': 'IMIN and JMIN 2', 'one': 'IMIN and JMIN 1', 'three': 'IMIN and JMIN 3', 'msec': 'IMIN and JMIN 2, MSEC alone'}[k]
            check(r.status == 0 and bounds(r) == [(want, want)] and len(top(r)) == 3, '%s, %s: the smallest sizes are %s' % (name, what, want), seen(r) + str(bounds(r)))
            check(r.out.count(WARNING) == warned, '%s, %s: %s' % (name, what, 'one warning, for the correlation in the criterion' if warned else 'no warning'), r.out.count(WARNING))
        check(top(runs['none', main]) == top(runs['three', main]), '%s: no IMIN and JMIN gives the search of 3 and 3' % name, '')
        check(moves(runs['none', main]) and min(min(x) for x in moves(runs['none', main])) >= 3, '%s, no IMIN and JMIN: no block of the search is below 3' % name, moves(runs['none', main]))
    for n in ('COR', 'CORR', 'CORC', 'KENDALL', 'KENDALLR', 'SPEARMAN', 'SPEARMANR', 'SPEARMANC'):
        r = t.tool('warned-' + n, 'new', n, good([n]), MINER, ARGS, (), 'MSECnonull')
        check(r.out.count(WARNING) == 1, '%s with 2 and 2: one warning' % n, seen(r))
    r = t.tool('warned-pre', 'new', 'MSEC', good(['MSEC']), MINER, ARGS, (), 'KENDALLCnonull')
    check(r.out.count(WARNING) == 1, 'a preliminary criterion with KENDALLC: one warning', seen(r))
    # what a search writes of its parameters, and reads again
    a = runs['none', MINER]
    written = [f for f in t.files(a.dir) if f.endswith('parameters.txt')]
    lines = re.findall(r'(?m)^(NULL_IMIN|NULL_JMIN|IMIN|JMIN) = ([^#]*?) *#', read(os.path.join(a.dir, written[0]))) if written else []
    check(len(lines) == 4 and set(dict(lines).values()) == {''}, 'the parameter file that the search writes gives no sizes either, so a search from it reads tables without sizes in their names from 2 too', lines)


def same_search():
    print('== 5. What does not change: searches with 2 and 2 and a fixed seed, and tables without sizes in the name ==')
    jobs = {}
    for name, main in (('Miner', MINER), ('MinerFast', FAST)):
        for k, crit, sizes, ed in (('named', J, 'g2_10_e2_8', ()), ('unnamed', J, None, ()), ('feat', J + '_feat', 'g2_10_e2_8', t.with_data('feat')), ('unnamed-3', J, None, mins(3))):
            for s in ('new', 'ref'):
                jobs[name, k, s] = submit(t.tool, 'search-%s-%s' % (name, k), s, crit, good(sizes=sizes, feat='feat' in crit), main, ARGS, (), 'MSECnonull', ed)
    for (name, k, s), j in jobs.items():
        if s == 'new':
            a, b = j.result(), jobs[name, k, 'ref'].result()
            check(a.status == b.status == 0 and len(top(a)) == 3 and top(a) == top(b), '%s, %s: trajectory and rankings of master' % (name, k), seen(a) + seen(b))


CLASSES = {'MAKflow': 'DataMining.MAKflow', 'v1': 'DataMining.MAKflow_v1', 'Cori': 'DataMining.MAKflow_Cori_SLURM_v3', 'JBEI v2': 'DataMining.MAKflow_JBEI_SLURM_v2'}


def plain():
    return read(os.path.join(t.F11, 'params_main.template.txt')).replace('__OUTDIR__', t.WORK).replace('__FIXDIR__', t.F11).replace('__RMETHODS__', t.JARS['new'][1])


def averaged(first, last=6):
    sizes = range(first, last + 1)
    return 'NaN\t%s\n' % '\t'.join(map(str, sizes)) + ''.join('%d\t%s\n' % (x, '\t'.join(repr(0.3 * math.exp(-(x + g) / 5)) for g in sizes)) for x in sizes)


def level(name, cls, n, first=3, given=None, label=J, stop=None, makes_nulls=False, starts=None, template=(), beside=None, nsamp=4, base='expr_main', prepare=None):
    """Levels n to stop of one variant in a workspace whose null tables start at first; given: imin and jmin of its parameter file, or None for no lines;
    nsamp: that of the flow, while the null tables are always of 4; base: the name of the data; prepare: changes the workspace before the flow starts"""
    d = os.path.join(t.WORK, 'flow', name)
    prefix = '%s_nulls_abs000_g%d_6_e%d_6_n4_' % (base, first, first)
    for s in ('level1.1', 'level2.0', 'level2.1/files_of_interest', 'level4.1', 'level5.1', 'level6.0', 'level6.1', 'level14.1'):
        os.makedirs(os.path.join(d, s))
    for w in (d, d + '/level1.1'):
        shutil.copy(os.path.join(t.F11, 'expr_main.txt'), '%s/%s.txt' % (w, base))
    for f in ('.Rdata', '_geneids.txt', '_expids.txt'):
        shutil.copy(os.path.join(t.FIX, 'expr_main' + f), d + '/level1.1/' + base + f)
    for c in THREE:
        for k, a in (('median', 0.4), ('halfIQR', 0.1)):
            t.table('%s/level5.1/%s%s_%s_full.txt' % (d, prefix, c, k), a, 0.01, genes=7 - first, experiments=7 - first, first=(first, first))
            write('%s/level4.1/%s%s_%s_raw.txt' % (d, prefix, c, k), averaged(first))
    for f in ('level6.1/%s_STARTS_abs0_I10_100_J10_50_RC.txt' % base, 'level14.1/refinement_input.txt'):
        write(os.path.join(d, f), starts or read(os.path.join(t.F56, 'blocks_two.txt')))
    if n > 2:
        write(d + '/level2.0/' + ('run_nulls.sh' if cls == 'Cori' else base + '_make_nulls.tasks'), 'java DataMining.MakeNull -out %s/level2.1/files_of_interest/%s_1 -gmin %d -gmax 6 -emin %d -emax 6\n' % (d, prefix, first, first))
        if cls == 'Cori':
            write('%s/level2.0/%s_make_nulls.tasks' % (d, base), '1\n')
    text = plain()
    for k, v in template:
        text, n_lines = re.subn(r'(?m)^%s = [^#\n]*' % k, lambda m: '%s = %s ' % (k, v), text)
        if not n_lines:
            text += '%s = %s #\n' % (k, v)
    write(d + '/template.txt', text)
    write(d + '/flow.txt', 'R = %s\nstart = %d\nstop = %d\ndata = %s.txt\ncrit = %s\nrefine = y\nrunminer_param = %s/template.txt\nlocalpath = %s/\nworkspace = %s\nabs = 0,0,0\n%simax = 6\njmax = 6\nnsamp = %d\nmaxnulljobs = 3\n'
          % (t.JARS['new'][1], n, stop or n, base, label, d, os.path.dirname(d), os.path.basename(d), '' if given is None else '%s = 3\n' % given if isinstance(given, str) else 'imin = %d\njmin = %d\n' % (given, given), nsamp))
    if makes_nulls:
        for seed in '123':
            makenull(d, '%s/level2.1/files_of_interest/%s_%s' % (d, prefix, seed), first, seed)
            if beside:
                makenull(d, '%s/level2.1/files_of_interest/%s_%s' % (d, prefix.replace('_g%d_6_e%d_' % (first, first), '_g%d_6_e%d_' % (beside, beside)), seed), beside, seed)
    if prepare:
        prepare(d)
    r = flow(d, cls)
    # the template is the same as before, and no parameter file was made next to it or by level 7 or 15
    r.untouched = read(d + '/template.txt') == text and not os.path.exists(d + '/template.txt_run.txt') and not r.params
    return r


def flow(d, cls, start=None):
    """Runs the flow of a workspace, from another level when start is given"""
    if start:
        write(d + '/flow.txt', re.sub(r'(?m)^(start|stop) = .*', lambda m: '%s = %d' % (m.group(1), start), read(d + '/flow.txt')))
    r = t.java(d, t.JARS['new'][0], ['Issue222FastPoll', CLASSES[cls], '-parameters', 'flow.txt'] + (['-stdout', 'n'] if cls in ('MAKflow', 'JBEI v2') else []), timeout=170)
    r.errors = [l for l in r.out.split('\n') if l.startswith('ERROR: ') and 'account and/or ' not in l]
    r.params = {}
    for f in sorted(glob.glob(d + '/level7_iter1.1/**/*parameters.txt', recursive=True) + glob.glob(d + '/level15.1/**/*parameters.txt', recursive=True)):
        r.params[f] = {k: v for k, v in re.findall(r'(?m)^([A-Z_]+) = ([^#\n]*?) *#', read(f))}
    return r


def makenull(d, out, first, seed):
    logs = '%s/logs-null-%d-%s' % (d, first, seed)
    os.makedirs(logs)
    a = {'-source': t.JARS['new'][1], '-intxt': t.FIX + '/expr_main.txt', '-inR': t.FIX + '/expr_main.Rdata', '-out': out, '-gmin': str(first), '-gmax': '6', '-emin': str(first), '-emax': '6',
         '-nsamp': '4', '-genes': t.FIX + '/expr_main_geneids.txt', '-seed': seed, '-crits': J, '-frxnsign': 'F', '-abs': '0,0,0', '-debug': 'n'}
    return t.java(logs, t.JARS['new'][0], ['DataMining.MakeNull'] + [x for kv in a.items() for x in kv])


def defaults():
    print('== 6. MAKflow and its older variants: 3 by default, and the first sizes of the tables in the parameter files ==')
    jobs = {(c, n, g): submit(level, 'default-%s-%d-%s' % (c.replace(' ', '-'), n, g), c, n, g or 3, g) for c in CLASSES for n in (2, 7, 15) for g in (None, 2)}
    for (c, n, g), j in jobs.items():
        r = j.result()
        want, what = str(g or 3), '%s, level %d, %s' % (c, n, 'imin and jmin 2' if g else 'no imin and jmin')
        if n == 2:
            text = '\n'.join(read(f) for f in glob.glob(r.dir + '/level2*/*') + glob.glob(r.dir + '/*null*') if os.path.isfile(f))
            sizes = set(re.findall(r'-gmin (\d+) -gmax 6 -emin (\d+) -emax 6', text))
            check(sizes == {(want, want)} and '_g%s_6_e%s_6_n4_' % (want, want) in text, '%s: the null tasks start at %s and %s' % (what, want, want), seen(r) + str(sizes) + str(r.errors))
        else:
            got = {tuple(p.get(k) for k in ('IMIN', 'JMIN', 'NULL_IMIN', 'NULL_JMIN')) for p in r.params.values()}
            check(r.status == 0 and len(r.params) >= 1 and got == {(want,) * 4}, '%s: the searches get %s, and so do NULL_IMIN and NULL_JMIN' % (what, want), seen(r) + str(got) + str(r.errors) + r.err[-200:])
        check(r.status == 0 and r.out.count(WARNING) == (1 if g else 0), '%s: %s' % (what, 'one warning' if g else 'no warning'), seen(r) + str(r.out.count(WARNING)))
    r = level('default-no-correlation', 'MAKflow', 2, 2, 2, 'MSEC_FEMC')
    check(r.status == 0 and WARNING not in r.out, 'MAKflow, imin and jmin 2, no correlation in the criterion: no warning', seen(r))




def starts():
    print('== 7. Starts below the smallest size ==')
    blocks = read(os.path.join(t.F56, 'blocks_two.txt')).split('\n')
    rows = [blocks[0]] + [blocks[1].replace('1,2,3,4/1,2,3', b) for b in ('1,2,3,4/1,2,3', '1,2,3,4/1,2', '1,2/1,2,3')]
    text = '\n'.join(rows) + '\n'
    for crit in (J, 'MSECnonull'):
        for what, ed, want in (('3 and 3', mins(3), {'1,2,3,4/1,2,3'}), ('no IMIN and JMIN', NO_MIN, {'1,2,3,4/1,2,3'}), ('2 and 2', (), {'1,2,3,4/1,2,3', '1,2,3,4/1,2', '1,2/1,2,3'})):
            d = t.fresh('starts-%s-%s' % (crit, what.replace(' ', '-')))
            t.parameters(d, 'new', crit, good()(d), edits=ed)
            write(d + '/starts.txt', text)
            r = t.java(d, t.JARS['new'][0], ['DataMining.CreateParamSet', '-param', 'params.txt', '-in', 'starts.txt', '-out', d + '/made', '-samp', '1', '-minsamp', '0', '-top', 'y', '-silent', 't', '-crits', crit.upper()])
            files = sorted(glob.glob(d + '/made*/*parameters.txt'))
            got = {re.search(r'(?m)^INIT_BLOCKS = \{?([^}#]*?)\}? *#', read(f)).group(1).strip() for f in files}
            skipped = [l for l in r.out.split('\n') if l.startswith('no parameter file for the start ')]
            check(got == want and len(skipped) == 3 - len(want), 'CreateParamSet, %s, %s: a parameter file for each start that the search takes, and a line for each other' % (crit, what), seen(r) + str(got) + str(skipped))
            for f in files[:3] if what == '3 and 3' else []:
                q = t.fresh('start-%s-%d' % (crit, files.index(f)))
                write(q + '/params.txt', re.sub(r'(?m)^OUTDIR = [^#]*#', 'OUTDIR = %s/ #' % q, read(f)))
                s = t.java(q, t.JARS['new'][0], [MINER] + ARGS)
                check(s.status == 0 and len(top(s)) == 3, 'the search of that file is made, %s' % crit, seen(s))
    r = t.tool('start-refused', 'new', 'MSECnonull', lambda d: {}, MINER, ARGS, (), 'MSECnonull', mins(3) + (('INIT_BLOCKS = {1,2,3,4/1,2,3} ', 'INIT_BLOCKS = {1,2,3,4/1,2} '),))
    check('starting point is below the minimum data size' in r.out and not top(r), 'a search without calibration refuses a start of 2 experiments with 3 and 3 too', seen(r))


def restarts():
    print('== 8. A workspace made with the old default, and no imin and jmin in its parameter file ==')
    hint = ('imin = 2', 'jmin = 2')
    jobs = {(c, n): submit(level, 'restart-%s-%d' % (c.replace(' ', '-'), n), c, n, 2, None, makes_nulls=n == 4) for c in CLASSES for n in (3, 4, 5, 7, 15)}
    for (c, n), j in jobs.items():
        r = j.result()
        said = [e for e in r.errors if all(h in e for h in hint) and '_g2_6_e2_6_' in e]
        made = [f for f in glob.glob(r.dir + '/level[45].1/*') if '_g3_6_e3_6_' in f]
        check(r.status == 1 and len(said) == 1 and not r.params and not made, '%s, a restart at level %d: the flow ends with status 1, names a table and says what to set, and nothing is made' % (c, n), seen(r) + str(r.errors) + str(made[:2]) + str(len(r.params)))
    jobs = {(c, n): submit(level, 'restart-two-%s-%d' % (c.replace(' ', '-'), n), c, n, 2, 2, makes_nulls=n == 4) for c in CLASSES for n in (4, 5, 7)}
    for (c, n), j in jobs.items():
        r = j.result()
        there = glob.glob(r.dir + {4: '/level4.1/*_g2_6_e2_6_*_raw.txt', 5: '/level5.1/*_g2_6_e2_6_*_full.txt', 7: '/level7_iter1.1/**/*parameters.txt'}[n], recursive=True)
        check(r.status == 0 and not r.errors and there, '%s, the same with imin = 2 and jmin = 2: level %d goes on with the tables' % (c, n), seen(r) + str(r.errors))

    # the same when nsamp differs as well (issue 245): the older variants average every table, whatever its name
    jobs = {(c, n): submit(level, 'restart-nsamp-%s-%d' % (c.replace(' ', '-'), n), c, n, 2, None, makes_nulls=n == 4, nsamp=10) for c in CLASSES for n in (3, 4) if n == 3 or c != 'MAKflow'}
    for (c, n), j in jobs.items():
        r = j.result()
        check(r.status == 1 and len(r.errors) == 1 and all(w in r.errors[0] for w in hint + ('_g2_6_e2_6_n4_', 'nsamp')) and not glob.glob(r.dir + '/level4.1/*_g3_6_e3_6_*'),
              '%s, level %d, no imin and jmin, and %s from 2 with another nsamp: it stops, names one and says what to set' % (c, n, 'null tasks' if n == 3 else 'null tables'), seen(r) + str(r.errors))
    # tables and tasks of the right sizes with another nsamp go on as before, and sizes in the name of the data do not count
    def data_with_sizes(d):
        f = d + '/level2.0/expr_main_make_nulls.tasks'
        write(f, read(f).replace('MakeNull ', 'MakeNull -intxt %s/sim_g7_9_e7_9_x.txt ' % d))
    r = level('nsamp-tasks', 'v1', 3, 3, 3, nsamp=10, prepare=data_with_sizes)
    check(r.status == 0 and not r.errors, 'v1, level 3, null tasks of the right sizes with another nsamp, and data with sizes in its name: it goes on', seen(r) + str(r.errors))
    r = level('nsamp-tables', 'v1', 4, 3, 3, nsamp=10, makes_nulls=True)
    check(r.status == 0 and not r.errors and glob.glob(r.dir + '/level4.1/*_g3_6_e3_6_n10_*_raw.txt'), 'v1, level 4, null tables of the right sizes with another nsamp: it goes on', seen(r) + str(r.errors))
    # the advice comes from tables of the same component only (issue 247): MSE is the start of MSEC
    def mse_from_two(d):
        for k, a in (('median', 0.4), ('halfIQR', 0.1)):
            t.table('%s/level5.1/expr_main_nulls_abs000_g2_6_e2_6_n4_MSE_%s_full.txt' % (d, k), a, 0.01, genes=5, experiments=5, first=(2, 2))
    for what, first, prepare, advised in (('there are tables of MSEC from 2', 2, None, False), ('there are tables of MSE from 2 and of MSEC from 3', 3, mse_from_two, True)):
        jobs = {c: submit(level, 'mse-%s-%d' % (c.replace(' ', '-'), first), c, 7, first, None, label='MSE', prepare=prepare) for c in CLASSES}
        for c, j in jobs.items():
            r = j.result()
            check(r.status == 1 and len(r.errors) == 1 and ('imin = 2' in r.errors[0]) == advised and not r.params, '%s, level 7, MSE from 3, %s: it stops, and %s to set imin = 2' % (c, what, 'says' if advised else 'does not say'), seen(r) + str(r.errors))

    for c in ('v1', 'Cori', 'JBEI v2'):
        r = level('restart-both-' + c.replace(' ', '-'), c, 4, 2, 3, makes_nulls=True, beside=3)
        check(r.status == 1 and len(r.errors) == 1 and '_g2_6_e2_6_' in r.errors[0] and 'averages every table' in r.errors[0] and 'imin = 2' not in r.errors[0] and not glob.glob(r.dir + '/level4.1/*_g3_6_e3_6_*'),
              '%s, level 4 with tables of this run and of other sizes in one directory: it stops, and says to move the others away' % c, seen(r) + str(r.errors))


def mean():
    print('== 9. Tables that the template names, as those of the mean with USE_MEAN: first sizes of their own ==')
    own = {n: {k: t.table('%s/mean/%s_%s.txt' % (t.WORK, n, k), a, 0.01, genes=5, experiments=5, first=(2, 2)) for k, a in (('median', 0.4), ('halfIQR', 0.1))} for n in ('expr_g2_6_e2_6_X', 'plain')}
    jobs = {(c, n, l): submit(level, 'mean-%s-%s-%d' % (c.replace(' ', '-'), n, l), c, l, 3, 3 if n == 'plain' else None, template=(('USE_MEAN', 'true'), ('MEANCMEAN_PATH', own[n]['median']), ('SDCMEAN_PATH', own[n]['halfIQR'])))
            for c in CLASSES for n in own for l in (7, 15)}
    searches = {}
    for (c, n, l), j in jobs.items():
        r, named = j.result(), n != 'plain'
        what = '%s, level %d, a table of the mean from 2, %s' % (c, l, 'which its name says' if named else 'without sizes in its name')
        got = {(p.get('NULL_IMIN'), p.get('NULL_JMIN'), p.get('MEANCMEAN_PATH')) for p in r.params.values()}
        check(r.status == 0 and got == {('', '', own[n]['median'])}, what + ': the parameter files have no NULL_IMIN and NULL_JMIN, which would be wrong for one of the tables', seen(r) + str(got))
        warned = [x for x in r.out.split('\n') if x.startswith('WARNING: the name of the null table ') and own[n]['median'] in x and 'imin = 3' in x]
        check(r.status == 0 and len(warned) == (0 if named else 1), what + (': no warning' if named else ': one warning says from where it is read'), seen(r) + str(warned))
        if r.params:
            d = t.fresh('mean-search-%s-%s-%d' % (c.replace(' ', '-'), n, l))
            write(d + '/params.txt', re.sub(r'(?m)^OUTDIR = [^#]*#', 'OUTDIR = %s/ #' % d, read(sorted(r.params)[0])))
            searches[what, named] = submit(t.java, d, t.JARS['new'][0], [MINER, '-param', 'params.txt', '-debug', '0'])
    for (what, named), j in searches.items():
        s = j.result()
        line = [x for x in s.out.split('\n') if x.startswith('the null tables start at ')]
        words = ('3 genes (from the file name) and 3 experiments (from the file name): MSEC, FEMC, KENDALLC', '2 genes (from the file name) and 2 experiments (from the file name): MEDCMEAN' if named else '3 genes (from IMIN) and 3 experiments (from JMIN): MEDCMEAN')
        check(s.status == 0 and len(line) == 1 and all(w in line[0] for w in words), what + ': the search reads each table from its own first sizes', seen(s) + str(line))
    # without sizes in the name, and the file of the flow leaves imin or jmin out: nobody can tell where the table starts
    plain_, other = own['plain'], own['expr_g2_6_e2_6_X']
    jobs = {(c, l, g): submit(level, 'mean-stop-%s-%d-%s' % (c.replace(' ', '-'), l, g or 'none'), c, l, 3, g, template=(('USE_MEAN', 'true'), ('MEANCMEAN_PATH', other['median']), ('SDCMEAN_PATH', plain_['halfIQR'])))
            for c in CLASSES for l in (7, 15) for g in (None, 'imin', 'jmin')}
    for (c, l, g), j in jobs.items():
        r, missing = j.result(), {None: 'imin and jmin', 'imin': 'jmin', 'jmin': 'imin'}[g]
        ok = r.status == 1 and len(r.errors) == 1 and all(w in r.errors[0] for w in ('SDCMEAN_PATH = ' + plain_['halfIQR'], 'does not give %s,' % missing, '_g2_200_e2_100_', 'where the table starts'))
        check(ok and r.untouched,
              '%s, level %d, a table of the mean without sizes in its name, and no %s: it stops before a parameter file is written, and names the table and both ways out' % (c, l, missing), seen(r) + str(r.errors) + str(r.params.keys()))
    # a table that the search does not read stops nothing
    for c in CLASSES:
        r = level('mean-unused-' + c.replace(' ', '-'), c, 7, 3, None, template=(('USE_MEAN', 'true'), ('MEANCMEAN_PATH', other['median']), ('SDCMEAN_PATH', other['halfIQR']), ('MEANRMEAN_PATH', plain_['median']), ('SDRMEAN_PATH', plain_['halfIQR'])))
        check(r.status == 0 and r.params, '%s, no imin and jmin, and tables of the mean of rows without sizes, which a criterion of columns does not use: it goes on' % c, seen(r) + str(r.errors))
    r = level('precrit-mean-unused', 'JBEI v2', 7, 3, None, label='MSEC\nprecrit = MEDRMEAN', template=(('MEANRMEAN_PATH', other['median']), ('SDRMEAN_PATH', other['halfIQR']), ('MEANCMEAN_PATH', plain_['median']), ('SDCMEAN_PATH', plain_['halfIQR'])))
    check(r.status == 0 and r.params, 'JBEI v2, no imin and jmin, and tables of the mean of columns without sizes, when only the preliminary criterion has a mean, that of rows: it goes on', seen(r) + str(r.errors))
    r = level('precrit-mean-stop', 'JBEI v2', 7, 3, None, label='MSEC\nprecrit = MEDRMEAN', template=(('MEANRMEAN_PATH', other['median']), ('SDRMEAN_PATH', plain_['halfIQR'])))
    check(r.status == 1 and len(r.errors) == 1 and 'SDRMEAN_PATH = ' + plain_['halfIQR'] in r.errors[0] and r.untouched, 'JBEI v2, no imin and jmin, and a table of the preliminary criterion without sizes: it stops', seen(r) + str(r.errors))
    r = level('crit-mean-stop', 'JBEI v2', 7, 3, None, label='MEDCMEAN\nprecrit = MSER', template=(('MEANCMEAN_PATH', other['median']), ('SDCMEAN_PATH', other['halfIQR']), ('MEANRMEAN_PATH', other['median']), ('SDRMEAN_PATH', plain_['halfIQR'])))
    check(r.status == 1 and len(r.errors) == 1 and 'SDRMEAN_PATH = ' + plain_['halfIQR'] in r.errors[0] and r.untouched, 'JBEI v2, no imin and jmin, a criterion of the mean, and a preliminary one of rows, which then reads the mean of rows, without sizes: it stops', seen(r) + str(r.errors))
    for c in ('v1', 'Cori'):
        r = level('spearman-nonull-' + c, c, 7, 3, None, label='SPEARMAN_nonull', template=(('MEANSPEAR_PATH', plain_['median']), ('SDSPEAR_PATH', plain_['halfIQR'])))
        check(r.status == 0 and r.params, '%s, no imin and jmin, SPEARMAN_nonull, and tables of SPEARMAN without sizes: it goes on' % c, seen(r) + str(r.errors))
    for c in ('v1', 'Cori', 'JBEI v2'):
        r = level('madr-stop-' + c.replace(' ', '-'), c, 7, 3, None, label='MADR', template=(('MEANMADR_PATH', plain_['median']), ('SDMADR_PATH', plain_['halfIQR'])))
        check(r.status == 1 and len(r.errors) == 1 and 'MEANMADR_PATH = ' + plain_['median'] in r.errors[0] and not r.params, '%s, a table of MADR without sizes in its name, and no imin and jmin: it stops' % c, seen(r) + str(r.errors))
    # the older variants also leave these to the template
    for c in ('v1', 'Cori', 'JBEI v2'):
        r = level('template-madr-' + c.replace(' ', '-'), c, 7, 3, None, label='MADR', template=(('MEANMADR_PATH', own['expr_g2_6_e2_6_X']['median']), ('SDMADR_PATH', own['expr_g2_6_e2_6_X']['halfIQR'])))
        got = {(p.get('NULL_IMIN'), p.get('NULL_JMIN'), p.get('MEANMADR_PATH')) for p in r.params.values()}
        check(r.status == 0 and got == {('', '', own['expr_g2_6_e2_6_X']['median'])}, '%s, a table of MADR from 2 in the template: no NULL_IMIN and NULL_JMIN' % c, seen(r) + str(got) + str(r.errors))


def four_starts(*keep):
    """A file of starts of 4 and 3, 4 and 2, 2 and 3, and 4 and 4 genes and experiments: the second and the third are below 3"""
    blocks = read(os.path.join(t.F56, 'blocks_two.txt')).split('\n')
    return '\n'.join([blocks[0]] + [blocks[1].replace('1,2,3,4/1,2,3', b) for i, b in enumerate(('1,2,3,4/1,2,3', '1,2,3,4/1,2', '1,2/1,2,3', '2,3,4,5/1,2,3,4')) if not keep or i in keep]) + '\n'


def named(r, n):
    """The parameter files and the outputs that the tasks of level 8 or 16 name"""
    where = r.dir + {8: '/level8_iter1.0/', 16: '/level16.0/'}[n]
    tasks = ''.join(read(f) for f in glob.glob(where + '*.tasks'))
    scripts = [read(f) for f in glob.glob(where + '*.sh')]
    lines = [scripts[0].replace('$1', l.split()[-1]) for l in tasks.splitlines()] if scripts else tasks.splitlines()
    return [re.search(r'-param (\S+)', l).group(1) for l in lines], [x for l in lines for x in re.findall(r'(?:&> |hostname >  )([^\s;]+)', l)]


def tasks():
    print('== 10. Levels 8 and 16: tasks for the starts that have a parameter file, and level 10 (issue 237) ==')
    text = four_starts()
    jobs = {(c, a): submit(level, 'tasks-%s-%d' % (c.replace(' ', '-'), a), c, a, 3, 3, stop=a + 1, starts=text) for c in CLASSES for a in (7, 15)}
    for (c, a), j in jobs.items():
        r, n = j.result(), a + 1
        what = '%s, levels %d and %d' % (c, a, n)
        there = sorted(glob.glob(r.dir + {7: '/level7_iter1.1/expr_main_1/*', 15: '/level15.1/expr_main_1/*'}[a] + '__parameters.txt'))
        for again in (False, True):
            if again:
                for f in glob.glob(r.dir + '/level%d*.0/*' % n):
                    os.remove(f)
                for p in there:  # of a run before with other names, which the tasks leave alone
                    shutil.copy(p, os.path.join(os.path.dirname(p), 'an_old_run' + re.search(r'_\d+__[^/]*$', p).group(0)))
                what, r = '%s, a restart at level %d' % (c, n), flow(r.dir, c, n)
            params, outs = named(r, n)
            check(r.status == 0 and len(there) == 2 and sorted(os.path.normpath(p) for p in params) == sorted(os.path.normpath(p) for p in there), what + ': a task for each of the two parameter files and no other', seen(r) + str(r.errors) + str(params) + str(there))
            stems = {os.path.basename(p)[:-len('__parameters.txt')] for p in there}
            check(outs and {re.sub(r'_(out.txt|host[.].*)$', '', os.path.basename(o)) for o in outs} == stems, what + ': the outputs have the names of the runs', outs)
            said = [l for l in r.out.split('\n') if 'starts of ' in l and '2 of the 4 ' in l]
            check(len(said) == 1 and '3 genes' in said[0] and '3 experiments' in said[0], what + ': one line says how many starts have none and why', said)
    # every start is below the smallest size
    jobs = {(c, a): submit(level, 'tasks-none-%s-%d' % (c.replace(' ', '-'), a), c, a, 3, 3, stop=a + 1, starts=four_starts(1, 2)) for c in CLASSES for a in (7, 15)}
    for (c, a), j in jobs.items():
        r = j.result()
        check(r.status == 1 and len(r.errors) == 1 and 'nothing to search: 2 of the 2 starts of ' in r.errors[0] and not glob.glob(r.dir + '/level%d*.0/*.tasks' % (a + 1)), '%s, level %d, no start is large enough: it stops, and writes no task file' % (c, a + 1), seen(r) + str(r.errors))
    # level 10: two of the four starts are searched. wc of macOS writes blanks before the number, and the flow then knows no number of starts; this one writes it as wc of Linux does
    shim = os.path.join(t.WORK, 'bin')
    os.makedirs(shim)
    write(shim + '/wc', '#!/bin/bash\n/usr/bin/wc "$@" | sed "s/^ *//"\n')
    os.chmod(shim + '/wc', 0o755)
    path = os.environ['PATH']
    os.environ['PATH'] = shim + ':' + path
    for c in CLASSES:
        d, warns = os.path.join(t.WORK, 'flow', 'tasks-%s-7' % c.replace(' ', '-')), c in ('MAKflow', 'JBEI v2')
        # MAKflow and JBEI v2 warn below 30 percent, and v1 and Cori stop below 90
        for finished, want in ((1, True), (0, False)) if warns else ((2, True), (1, False)):
            for p in glob.glob(d + '/level7_iter1.1/results/*'):
                os.remove(p)
            for p in sorted(glob.glob(d + '/level7_iter1.1/expr_main_1/*__parameters.txt'))[:finished]:
                for k in ('toplist', 'pre_top100', 'S_1_full_top100', 'batch_parameters'):
                    write('%s/level7_iter1.1/results/%s_%s.txt' % (d, os.path.basename(p)[:-len('__parameters.txt')], k), 'x\n')
            r = flow(d, c, 10)
            said = 'Less than 90% of the starting points' in r.out
            check(said != want and (r.status == 0) == (want or warns), '%s, level 10, %d of the two starts with a parameter file finished: %s' % (c, finished, 'no complaint' if want else 'it says that too few did'), seen(r) + str(r.errors))
        for p in glob.glob(d + '/level7_iter1.1/expr_main_1/*'):
            os.remove(p)
        write(d + '/level7_iter1.1/results/a_toplist.txt', 'x\n')
        for k in 'bcd':
            write(d + '/level7_iter1.1/results/%s.txt' % k, 'x\n')
        r = flow(d, c, 10)
        check('Less than 90% of the starting points' in r.out and (r.status == 0) == warns, '%s, level 10, a result and no parameter file: it says that too few finished' % c, seen(r) + str(r.errors))
    os.environ['PATH'] = path
    # imin = 1 counts as 2, as for CreateParamSet
    blocks = four_starts(0).split('\n')
    r = level('tasks-one-gene', 'MAKflow', 7, 1, 1, stop=8, starts='\n'.join(blocks[:2] + [blocks[1].replace('1,2,3,4/1,2,3', '1/1,2,3')]) + '\n')
    said = [l for l in r.out.split('\n') if ' starts of ' in l]
    check(r.status == 0 and len(r.params) == 1 and len(said) == 1 and '1 of them have fewer than 2 genes or 2 experiments' in said[0] and 'run the level before' not in said[0], 'MAKflow, imin and jmin 1, and a start of one gene: the line says that 2 is the smallest', seen(r) + str(said))
    # a preliminary criterion, in the two classes that have one
    for c in ('MAKflow', 'JBEI v2'):
        for a in (7, 15):
            r = level('tasks-precrit-%s-%d' % (c.replace(' ', '-'), a), c, a, 3, 3, label=J + '\nprecrit = MSEC', stop=a + 1, starts=four_starts())
            check(r.status == 0 and len(r.params) == 2 and {os.path.normpath(p) for p in named(r, a + 1)[0]} == {os.path.normpath(p) for p in r.params}, '%s, levels %d and %d with a preliminary criterion: a task for each of the two parameter files' % (c, a, a + 1), seen(r) + str(r.errors))
    # level 18 collects the output of every task of level 16, also after a start that has none
    d = t.fresh('collect')
    for i in (1, 3, 10):
        write('%s/out/fx_refine_%d__X_out.txt' % (d, i), 'a\n%d\tthe last block of start %d\nb\nrunLoop Total time 1\n' % (7, i))
    for where, want in (('out', ['1\tthe last block of start 1', '3\tthe last block of start 3', '10\tthe last block of start 10']), ('empty', [])):
        os.makedirs('%s/%s' % (d, where), exist_ok=True)
        r = t.java(d, t.JARS['new'][0], ['DataMining.CollectRefinementResults', '-indir', '%s/%s' % (d, where), '-name_prefix', 'fx_refine_', '-name_suffix', '__X_out.txt', '-outfile', '%s/%s.vbl' % (d, where)])
        got = [l for l in read('%s/%s.vbl' % (d, where)).split('\n') if l]
        check(r.status == 0 and got == want, 'level 18, %s: the last block of each' % ('outputs of the starts 1, 3 and 10' if want else 'no output'), seen(r) + str(got))


def later():
    print('== 11. Levels 14, 18 and 20 when the first starts have no parameter file (issue 255), and every block for the refinement (issue 254) ==')
    # the programs that these levels start are left out: each ends at once, and what it would write is there
    shim = os.path.join(t.WORK, 'bin-later')
    for name, text in (('java', 'exit 0'), ('sbatch', 'echo Submitted batch job 1'), ('squeue', 'exit 0')):
        os.chmod(write('%s/%s' % (shim, name), '#!/bin/bash\n%s\n' % text), 0o755)
    path, base = os.environ['PATH'], 'expr_0_main'  # the name of the data holds _0_ as well
    os.environ['PATH'] = shim + ':' + path
    blocks = ['1,2,3,4/1,2,3', '2,3,4,5/1,2,3,4', '1,2,3,4,9/1,2,3']
    end = '__%s__AG_%s__parameters.txt' % (J.upper(), SEED)

    def workspace(d):
        for where, start in (('level7_iter1.1', 'iter_0_%s_STARTS_abs0_I10_100_J10_50_RC_' % base), ('level15.1', base + '_refine_refinement_input_')):
            for i in (10, 2, 3):
                write('%s/%s/%s_1/%s%d%s' % (d, where, base, start, i, end), 'start %d\n' % i)
            write('%s/%s/%s_1/an_old_run_0%s' % (d, where, base, end), 'another run\n')
        for n in (13, 19):
            write('%s/level%d.1/results_%s_cut_scoreperc66.0_exprNaN_0.0.txt' % (d, n, base), 'x\n')
        write('%s/level14.1/results_%s_cut_scoreperc66.0_exprNaN_0.0_ocut_0.25_misscut_1.0_reconstructed.txt' % (d, base), '#number\tblock_area\tblock_id\n' + ''.join('%d\t12\t%s\n' % (i, b) for i, b in enumerate(blocks)))
        if 'later-14' in d:
            shutil.rmtree(d + '/level15.1')
    jobs = {(c, n): submit(level, 'later-%d-%s' % (n, c.replace(' ', '-')), c, n, 3, 3, stop=16 if n == 14 else n, base=base, prepare=workspace) for c in CLASSES for n in (14, 18, 20) if n != 14 or c in ('v1', 'Cori')}
    for (c, n), j in jobs.items():
        r, where = j.result(), {14: 'level14.0/param_example.txt', 18: 'level18.0/example_param/*', 20: 'level20.0/param_example.txt'}[n]
        got = [read(f) for f in glob.glob(r.dir + '/' + where)]
        check(got == ['start 2\n'] and (n == 18 or r.status == 0), '%s, level %d, starts 2, 3 and 10 have a parameter file: that of start 2 is the example' % (c, n), seen(r) + str(r.errors) + str(got))
        if n == 14:
            check([l for l in read(r.dir + '/level14.1/refinement_input.txt').split('\n') if l] == blocks, '%s, level 14: the three blocks are kept for the refinement' % c, read(r.dir + '/level14.1/refinement_input.txt'))
            check(r.status == 0 and len([p for p in r.params if '/level15.1/' in p]) == 3 and len(named(r, 16)[0]) == 3, '%s, levels 15 and 16 in the same run: a parameter file and a task for each of them' % c, seen(r) + str(r.errors) + str(r.params.keys()))
    os.environ['PATH'] = path


def main():
    t.POOL = t.ThreadPoolExecutor(max_workers=int(os.environ.get('ISSUE24_JOBS', '3')))
    r = t.java(t.fresh('names'), t.JARS['new'][0], ['Issue24Labels'])
    t.LABELS = [l.split(' ')[2] for l in r.out.split('\n') if l.startswith('LABEL ')][::2]
    os.makedirs(os.path.join(t.WORK, 'flow'), exist_ok=True)
    parts = (same_block, order, stops, smallest, same_search, defaults, starts, restarts, mean, tasks, later)
    only = os.environ.get('ISSUE222_PARTS', '').split()
    for part in parts:
        if only and part.__name__ not in only:
            continue
        try:
            part()
        except Exception as e:  # a part that cannot be finished on a jar is a failed check, and the others still run
            check(False, 'the part %s could not be finished' % part.__name__, repr(e))
    print('ISSUE222 MIN SIZES TOTAL pass=%d fail=%d' % (t.passed, t.failed), flush=True)
    return 1 if t.failed else 0


if __name__ == '__main__':
    sys.exit(main())
