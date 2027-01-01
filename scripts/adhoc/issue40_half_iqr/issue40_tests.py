# Date: 2026-12-31
# Issue: realmarcin/MAK #40 (the scale of the null tables is half the interquartile range).
# Purpose: The tests that issue40_run_tests.sh starts. MakeNull halves the interquartile range and names the table
#          halfIQR; a table named 0.5IQR holds the full range and is halved when it is read; the name of the file
#          decides, and a name that does not tell is refused. Every case is a run of a MAK class in a JVM of its own,
#          with real R and the Miner.R under test. The reference jar is master before this change, which takes the
#          values of a scale table as they are: it is given halves under the old name. The helpers and the
#          fixtures are those of the issue 24 tests.
# Inputs:  environment variables ISSUE24_*, set by the runner.
# Outputs: standard output: PASS, FAIL and OBSERVED lines and a total; ISSUE24_WORK/ with a directory per case.
# Usage:   through issue40_run_tests.sh
import glob
import math
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'issue24_missing_calibration'))
import issue24_calibration_tests as t  # noqa: E402

check, seen, read, write = t.check, t.seen, t.read, t.write
J, THREE = 'MSEC_KENDALLC_FEMC', ['MSEC', 'KENDALLC', 'FEMC']
ARGS = ['-param', 'params.txt', '-debug', '0']
WORDS = 'accepted are halfIQR (half the interquartile range, used as it is), 0.5IQR (the full interquartile range, halved when it is read) and sd between two underscores'
MIXED = 'there are scale tables of two kinds'
TURKISH = ('-Duser.language=tr', '-Duser.country=TR')


def halved(r):
    """The lines that say that a table is halved, as (parameter, path)"""
    return [tuple(x) for x in re.findall(r'(?m)^halved: (\S+) = (.*) holds full interquartile ranges, ', r.out)]


def scaled(paths, name, factor):
    """The same tables, with each scale table under another name and every value times a factor (1 or 0.5, which is exact)"""
    new = dict(paths)
    for key, path in paths.items():
        if key.startswith('SD'):
            rows = [[repr(float(x) * factor) for x in l.split('\t')] for l in read(path).splitlines()]
            os.remove(path)
            new[key] = write(os.path.join(os.path.dirname(path), name % key), '\n'.join('\t'.join(r) for r in rows) + '\n')
    return new


# the three forms of one set of tables. old: full ranges under the old name; new: their halves under the new name;
# ref: the halves under the old name, for the reference jar
FORMS = {'old': ('new', '0.5IQR_%s.txt', 1.0), 'new': ('new', 'halfIQR_%s.txt', 0.5), 'ref': ('ref', '0.5IQR_%s.txt', 0.5)}


def three(start, name, paths_of, *args, **more):
    """One case with each form of its tables; start is t.probe or t.tool. name: the start of the names of the directories"""
    jobs = {}
    for form, (side, file, factor) in FORMS.items():
        jobs[form] = t.POOL.submit(start, name + '-' + form, side, more.get('criterion', J), lambda d, f=file, k=factor: scaled(paths_of(d), f, k), *args, **{k: v for k, v in more.items() if k != 'criterion'})
    return jobs


def results(jobs):
    return [jobs[f].result() for f in ('old', 'new', 'ref')]


def top(r):
    return {f: x for f, x in t.outputs(r.dir).items() if 'failed' not in f}


def said(r, keys):
    """Each table named once, with its path"""
    return sorted(k for k, _ in halved(r)) == sorted(keys) and all(os.path.basename(p) == '0.5IQR_%s.txt' % k for k, p in halved(r))


# ------------------------------------------------------------------ MakeNull

# every criterion that MakeNull scores in R, and the two that it computes from a map or a feature matrix
IN_R = ('MSE_MSER_MSEC_MADR_KENDALL_KENDALLR_KENDALLC_COR_CORR_CORC_EUC_EUCR_EUCC_SPEARMAN_SPEARMANR_SPEARMANC_FEM_FEMR_FEMC_'
        'MEAN_MEDRMEAN_MEDCMEAN_Binary_BinaryR_BinaryC')


def makenull(d, side, crits, seed='1234', prefix='null', out='tables', source=None, more=()):
    os.makedirs(os.path.join(d, out), exist_ok=True)
    logs = os.path.join(d, 'logs-%s-%s' % (out, seed))
    os.makedirs(logs)
    a = {'-source': source or t.JARS[side][1], '-intxt': t.FIX + '/expr_main.txt', '-inR': t.FIX + '/expr_main.Rdata', '-out': os.path.join(d, out, prefix),
         '-gmin': '3', '-gmax': '6', '-emin': '3', '-emax': '6', '-nsamp': '4', '-genes': t.FIX + '/expr_main_geneids.txt', '-seed': seed, '-crits': crits,
         '-frxnsign': 'F', '-abs': '0,0,0', '-debug': 'n', '-infeat': t.F11 + '/feat_main.txt', '-inTF': t.F11 + '/tf_map.txt'}
    a.update(more)
    return t.java(logs, t.JARS[side][0], ['DataMining.MakeNull'] + [x for kv in a.items() for x in kv])


def cells(path):
    """The sizes and the values of a table of MakeNull or InterPolateNulls: a table over both sizes has the number of experiments before each row,
    and an empty cell or NaN before the numbers of genes"""
    rows = [l.split('\t') for l in read(path).splitlines()]
    k = 1 if len(rows[1]) == len(rows[0]) and rows[0][0] in ('', 'NaN') else 0
    return rows[0], [r[:k] for r in rows[1:]], [[float(x) for x in r[k:]] for r in rows[1:]]


def halves(full, half, tolerance=0.0):
    """None when the sizes are the same and every value of the second table is half of the one in the first"""
    a, b = cells(full), cells(half)
    if a[:2] != b[:2] or [len(r) for r in a[2]] != [len(r) for r in b[2]]:
        return 'other sizes'
    bad = [(x, y) for r, s in zip(a[2], b[2]) for x, y in zip(r, s) if not abs(x / 2 - y) <= tolerance * abs(y)]
    return '%s is not half of %s' % bad[0][::-1] if bad else None


def make_null():
    print('== 1. MakeNull writes half the interquartile range ==')
    os.environ['ISSUE40_MINER_R'] = t.JARS['new'][1]
    jobs = {}
    for crit in ('MSER', 'FEMC', 'inter'):
        for chunked in 'FT':
            d = t.fresh('known-%s-%s' % (crit, chunked))
            jobs[crit, chunked] = d, t.POOL.submit(makenull, d, 'new', crit, source=os.path.join(HERE, 'issue40_scores.R'), more={'-chunked': chunked})
    for (crit, chunked), (d, j) in jobs.items():
        r = j.result()
        found = {}
        for kind in ('median', 'halfIQR', 'mean', 'sd'):
            fs = glob.glob(d + '/tables/*_expr_%s_%s_1234.txt' % (crit, kind))
            found[kind] = sorted({x for row in cells(fs[0])[2] for x in row}) if len(fs) == 1 else fs
        sd = found['sd'][0] if found['sd'] else 0
        check(r.status == 0 and found['median'] == [2.5] and found['halfIQR'] == [0.75] and found['mean'] == [2.5] and len(found['sd']) == 1 and abs(sd - math.sqrt(5 / 3)) < 1e-12,
              '%s, %s: the scores 1, 2, 3 and 4 in every cell give the median 2.5, the scale 0.75, the mean 2.5 and the standard deviation 1.29' % (crit, 'chunked' if chunked == 'T' else 'unchunked'), seen(r) + str(found))
    crits = IN_R + '_feat_MAXTF'
    for chunked in 'FT':
        ds = {s: t.fresh('as-master-%s-%s' % (chunked, s)) for s in ('new', 'ref')}
        rs = {s: t.POOL.submit(makenull, ds[s], s, crits, more={'-chunked': chunked}) for s in ds}
        new, ref = rs['new'].result(), rs['ref'].result()
        kept = lambda d: {os.path.relpath(f, d): f for f in glob.glob(d + '/tables*/*') if '/tables_out/' not in f}
        a, b = kept(ds['new']), kept(ds['ref'])
        scale = {f for f in b if '_0.5IQR_' in f}
        how = 'chunked' if chunked == 'T' else 'unchunked'
        check(new.status == ref.status == 0 and len(scale) == 27 and sorted(a) == sorted(f.replace('_0.5IQR_', '_halfIQR_') for f in b),
              '27 criteria, %s: the files of master, with halfIQR in place of 0.5IQR in the names of the 27 scale tables' % how, seen(new) + seen(ref) + str(sorted(set(a) ^ set(b))[:6]))
        wrong = [(f, halves(b[f], a.get(f.replace('_0.5IQR_', '_halfIQR_'), os.devnull))) for f in sorted(scale) if f.replace('_0.5IQR_', '_halfIQR_') in a and halves(b[f], a[f.replace('_0.5IQR_', '_halfIQR_')])]
        check(scale and not wrong and len(scale) == len([f for f in a if '_halfIQR_' in f]), '27 criteria, %s: every value of every scale table is half of that of master, to the last bit' % how, wrong[:3])
        others = [f for f in b if f not in scale]
        differ = [f for f in others if f not in a or open(a[f], 'rb').read() != open(b[f], 'rb').read()]
        check(len(others) >= 81 and not differ, '27 criteria, %s: the median, mean and sd tables, the values files and the rankings have the bytes of master' % how, differ[:5])


# ------------------------------------------------------------------ the score

def scoring(name, side, criterion, paths_of, blocks, which, edits=(), methods=None, pre=None):
    """Blocks scored with one criterion of the parameter file, with the gene labels, which the TF score needs, and the features"""
    d = t.fresh(name + '-' + side)
    if methods:
        edits = tuple(edits) + (('R_METHODS_PATH = %s ' % t.JARS[side][1], 'R_METHODS_PATH = %s ' % os.path.join(HERE, methods)),)
    return t.java(d, t.JARS[side][0], ['Issue40Probe', 'score', t.parameters(d, side, criterion, paths_of(d), pre, edits), which] + blocks)


def score():
    print('== 2. One block scored with an old table and with a new table of half its values ==')
    jobs = {}
    for n in t.C:
        if n not in t.UNSCORED:
            for which in ('full', 'pre'):
                jobs[n, which] = three(scoring, 'score-%s-%s' % (n, which), lambda d, n=n: t.tables(d, [n]), [t.B43, t.B34], which, criterion=t.C[n][0])
    for n, (key, (_, _, crit, _)) in zip(('TF', 'feat', 'inter'), t.OTHER.items()):
        for which in ('full', 'pre'):
            jobs[n, which] = three(scoring, 'score-%s-%s' % (n, which), lambda d, k=key: t.columns(d, k), [t.B43, t.B53], which, t.with_data(key), criterion=crit, methods='issue40_interactions.R' if key == 'inter' else None)
    for (n, which), j in jobs.items():
        old, new, ref = results(j)
        what = '%s, %s criterion' % (n, 'full' if which == 'full' else 'preliminary')
        key = t.C[n][3] if n in t.C else t.keys_of(n)[1]
        check(old.status == new.status == ref.status == 0 and len(old.scores) == 2 and all(any(t.numbers(s[1])) for s in old.scores) and old.scores == new.scores == ref.scores,
              what + ': two blocks have the same score to the last bit with the old table, with the new one, and on master with the halves', seen(old) + str(old.scores[:1]) + seen(new) + str(new.scores[:1]) + seen(ref) + str(ref.scores[:1]))
        check(said(old, [key]) and not halved(new), what + ': one line names the parameter and the file of the old table, and none the new one', str(halved(old)) + str(halved(new)))
        if n in t.C and which == 'full':
            slot, bad = t.C[n][4], []
            for (block, calibrated, raw), (g, e) in zip(old.scores, ((4, 3), (3, 4))):
                m, s = t.pair(n, g, e)
                want = 0.5 + math.atan((t.numbers(raw)[slot] - m) / (s / 2)) / math.pi
                if abs(t.numbers(calibrated)[slot] - want) > 1e-12:
                    bad.append('%s: %r, not %r' % (block, t.numbers(calibrated)[slot], want))
            check(len(old.scores) == 2 and not bad, what + ': it is the Cauchy distribution function with half the range of the old table as its scale', bad or seen(old))

    def binary(name, side, criterion, paths_of):
        d = t.fresh(name + '-' + side)
        return t.java(d, t.JARS[side][0], ['Issue40Probe', 'binary', t.parameters(d, side, criterion, paths_of(d), criterion, ())])

    def as_binary(d):
        p = t.tables(d, ['MSEC'])
        return dict(zip(t.BINARY['BINARY'], (p[k] for k in t.C['MSEC'][2:4])))
    old, new, ref = results(three(binary, 'score-Binary', as_binary, criterion='Binary'))
    lines = lambda r: [l for l in r.out.split('\n') if l.startswith('BINARY ')]
    check(old.status == 0 and len(lines(old)) == 2 and len(set(lines(old))) == 1 and lines(old) == lines(new) == lines(ref) and said(old, ['SDBINARY_PATH']) and not halved(new),
          'Binary: the loaded scale table of both criteria is the same with the old table, with the new one, and on master with the halves', ' / '.join(seen(r) + str(lines(r)) + str(halved(r)) for r in (old, new, ref)))


def programs():
    print('== 3. The miners and the scoring tools ==')
    four = lambda d: t.tables(d, THREE)
    keys = [t.C[n][3] for n in THREE]
    stages = (('RUN_SEQUENCE = sS ', 'RUN_SEQUENCE = sSBNM '),)
    jobs = {}
    for name, main in (('Miner', 'DataMining.RunMiner'), ('MinerFast', 'Issue54FastRun')):
        jobs[name + ', five stages', tuple(keys)] = three(t.tool, 'search-' + name, four, main, ARGS, (), J, stages)
        whole = lambda d: dict(t.tables(d, THREE), **t.columns(d, 'TF'))
        jobs[name + ' with TF', tuple(keys + ['SDTF_PATH'])] = three(t.tool, 'search-TF-' + name, whole, main, ARGS, (), J + '_MAXTF', stages + t.with_data('TF'), criterion=J + '_MAXTF')
    own = {'ScoreBlocks': ('DataMining.util.ScoreBlocks', ['-bic', 'blocks_trajectory.txt', '-param', 'params.txt', '-crits', J], ('blocks_trajectory.txt',), 150),
           'ListMergeMembers': ('DataMining.ListMergeMembers', ['-dir', 'blocks_groups.txt', '-crit', J, '-param', 'params.txt', '-out', 'merged.txt'], ('blocks_groups.txt',), 150),
           'ListMergeMembersPreComputed': ('DataMining.ListMergeMembersPreComputed', ['-dir', 'blocks_groups.txt', '-crit', J, '-param', 'params.txt', '-out', 'merged.txt'], ('blocks_groups.txt',), 150),
           # these two do not end by themselves after their work
           'ScoreMergedPairs': ('DataMining.util.ScoreMergedPairs', ['overlap_pairs.txt', 'blocks_pairs.txt', os.path.join(t.F11, 'expr_main.txt'), 'params.txt'], ('overlap_pairs.txt', 'blocks_pairs.txt'), 30),
           'TreeMergeMembers': ('DataMining.TreeMergeMembers', ['tree_levels.txt', 'blocks_groups.txt', 'treeout', J, 'params.txt', '0.001'], ('tree_levels.txt', 'blocks_groups.txt'), 30),
           'BootBlocks': ('Issue184Ends', ['DataMining.BootBlocks', '-', 'blocks_two.txt', 'params.txt'], ('blocks_two.txt',), 90)}
    for name, (main, args, inputs, limit) in own.items():
        jobs[name, tuple(keys)] = three(t.tool, 'tool-' + name, four, main, args, inputs, J, (), limit)
    for (name, keys), j in jobs.items():
        old, new, ref = results(j)
        ended = 'stopped by the test' if name in ('ScoreMergedPairs', 'TreeMergeMembers') else 0
        a, b, c = top(old), top(new), top(ref)
        if name == 'BootBlocks':
            a, b, c = ([re.sub(r'^\.+', '', x) for x in r.out.split('\n') if re.match(r'\.*(ref1|done \d+\t[\d.]+\tratio)', x)] + [read(f) for f in sorted(glob.glob(r.dir + '/*_bootblocks.txt'))] for r in (old, new, ref))
        check(old.status == new.status == ref.status == ended and a and a == b == c, name + ': the same results with the old tables, with the new ones, and on master with the halves', seen(old) + str(t.files(old.dir)) + seen(new) + seen(ref))
        check(said(old, keys) and not halved(new), name + ': each old table is named once as halved, and no new one', str(halved(old)) + str(halved(new)))


def once():
    print('== 4. A table is halved once ==')
    # one file for two components
    def shared(d):
        p = t.tables(d, THREE)
        os.remove(p['SDKENDALLC_PATH'])
        return dict(p, SDKENDALLC_PATH=p['SDMSEC_PATH'])

    def forms(d, name, factor):
        p = shared(d)
        one = scaled({k: p[k] for k in p if k != 'SDKENDALLC_PATH'}, name, factor)
        return dict(one, SDKENDALLC_PATH=one['SDMSEC_PATH'])
    runs = [t.probe('shared-' + form, side, J, lambda d: forms(d, name, factor), [t.B43, t.B34]) for form, (side, name, factor) in FORMS.items()]
    check(all(r.status == 0 and len(r.scores) == 2 for r in runs) and runs[0].scores == runs[1].scores == runs[2].scores, 'one scale table for two components: the scores of the two halves', [seen(r) + str(r.scores[:1]) for r in runs])
    check(sorted(k for k, _ in halved(runs[0])) == ['SDFEMC_PATH', 'SDKENDALLC_PATH', 'SDMSEC_PATH'], 'the same: a line for each parameter that names the table', halved(runs[0]))
    four = lambda d: t.tables(d, THREE)

    def reload(name, side, criterion, paths_of, pre=None, edits=()):
        d = t.fresh(name + '-' + side)
        return t.java(d, t.JARS[side][0], ['Issue40Probe', 'reload', t.parameters(d, side, criterion, paths_of(d), pre, edits), t.B43])
    for what, crit, pre, paths, edits in (('two-way tables', J, J, four, ()), ('a table with one column too', J + '_MAXTF', 'MSEC_KENDALLC_FEMC_MAXTF', lambda d: dict(four(d), **t.columns(d, 'TF')), t.with_data('TF'))):
        old, new, ref = results(three(reload, 'reload-' + crit, paths, pre, edits, criterion=crit))
        lines = lambda r: [l for l in r.out.split('\n') if l.startswith('SCORE ')]
        rounds = {w: {l.split(' ')[3] for l in lines(old) if l.split(' ')[1] == w} for w in ('full', 'pre')}
        check(old.status == 0 and len(lines(old)) == 8 and len(rounds['full']) == len(rounds['pre']) == 1 and lines(old) == lines(new) == lines(ref),
              what + ' loaded four times by one object, for both criteria: the score stays, and is that of the new tables and of master with the halves', seen(old) + str(lines(old)[:3]) + str(lines(new)[:1]) + str(lines(ref)[:1]))
        check(len(halved(old)) == len(set(halved(old))) == len([k for k in t.with_data('TF') if edits]) + 3, what + ' loaded four times: each is named once', halved(old))
        pre_ = lambda r: [l.split(' ', 2)[2] for l in r.out.split('\n') if l.startswith('PRELIMINARY ')]
        check(len(pre_(old)) == 12 and len(set(pre_(old))) == 3 and pre_(old) == pre_(new) == pre_(ref), what + ' loaded four times: the three scale tables of the preliminary criterion stay the halves too', str(pre_(old)[:4]) + str(pre_(new)[:1]) + str(pre_(ref)[:1]))

    def twice(name, side, criterion, paths_of, *more):
        return t.tool(name, side, criterion, paths_of, 'Issue40Probe', ['search', 'params.txt'], *more)
    old, new, ref = results(three(twice, 'two-searches', four, (), J, (('RUN_SEQUENCE = sS ', 'RUN_SEQUENCE = sSBNM '),)))
    check(old.status == new.status == ref.status == 0 and 'SEARCH 2' in old.out and top(old) and top(old) == top(new) == top(ref), 'two searches with one miner: the same results with the old tables, the new ones, and on master with the halves', seen(old) + seen(new) + seen(ref) + str(t.files(old.dir)))
    starts = (('N_BLOCK = 1 ', 'N_BLOCK = 2 '),)
    for name, main in (('Miner', 'DataMining.RunMiner'), ('MinerFast', 'Issue54FastRun')):
        old, new, ref = results(three(t.tool, 'two-starts-' + name, four, main, ARGS, (), J, starts))
        check(old.status == new.status == ref.status == 0 and top(old) and top(old) == top(new) == top(ref), name + ', two blocks to find: the same results with the old tables, the new ones, and on master with the halves', seen(old) + seen(new) + seen(ref) + str(t.files(old.dir)))
    # the parameter file that a run writes back names the tables as they were given
    old = t.fresh('written-back')
    r = t.tool('written-back-run', 'new', J, lambda d: scaled(four(d), '0.5IQR_%s.txt', 1.0), 'DataMining.RunMiner', ARGS, (), J)
    back = [read(f) for f in glob.glob(r.dir + '/*parameters.txt')]
    check(r.status == 0 and len(back) == 1 and all('%s = %s/0.5IQR_%s.txt' % (k, r.dir, k) in back[0] for k in ('SDMSEC_PATH', 'SDKENDALLC_PATH', 'SDFEMC_PATH')), 'the parameter file that a run writes back names the old tables as given', seen(r) + str(t.files(r.dir)))


def names():
    print('== 5. The name of the file says what a scale table holds ==')
    B, KEY = t.B43, 'SDMSEC_PATH'
    one = lambda path: (lambda d: dict(t.without(t.tables(d, ['MSEC']), KEY), **{KEY: write(os.path.join(d, path), read(t.named(d, KEY)))}))
    taken = {'as-it-is': (1, ['a_halfIQR_b.txt', 'halfIQR.txt', 'data_sd_x_MSEC_halfIQR_full.txt', 'null_MSEC_sd_1234.txt', 'x_0.5IQR/MSEC_sd_1.txt', 'sd_1_sd_2.txt']),
             'halved': (0.5, ['a_0.5IQR_b.txt', '0.5IQR.txt', 'data_sd_x_MSEC_0.5IQR_full.txt', 'x_halfIQR/MSEC_0.5IQR_full.txt', 'a_sd_b/MSEC_0.5IQR_full.txt'])}
    for how, (factor, paths) in taken.items():
        for i, path in enumerate(paths):
            r = t.probe('name-%s-%d' % (how, i), 'new', 'MSEC', one(path), [B])
            m, s = t.pair('MSEC', 4, 3)
            want = lambda raw: 0.5 + math.atan((raw - m) / (s * factor)) / math.pi
            check(r.status == 0 and len(r.scores) == 1 and abs(t.numbers(r.scores[0][1])[1] - want(t.numbers(r.scores[0][2])[1])) < 1e-12 and len(halved(r)) == (1 if factor == 0.5 else 0), 'a scale table %s is used %s' % (path, how.replace('-', ' ') if factor == 1 else 'with half its values'), seen(r) + str(r.scores))
    refused = {'x_halfIQR_y_0.5IQR.txt': 'holds both halfIQR and 0.5IQR', 'x_0.5IQR_y_halfIQR.txt': 'holds both halfIQR and 0.5IQR', 'x_0.5iqr_y_halfIQR.txt': 'holds both halfIQR and 0.5IQR',
               'MSEC_full.txt': 'holds none of the words', 'null_table_sd.txt': 'holds none of the words', 'x_SD_y.txt': 'holds none of the words', 'xsd_y.txt': 'holds none of the words', 'MSEC_IQR_full.txt': 'holds none of the words',
               'halfIQR/MSEC_full.txt': 'holds none of the words', 'x_0.5IQR_y/MSEC_full.txt': 'holds none of the words', 'x_sd_y/MSEC_full.txt': 'holds none of the words',
               'x_HALFIQR_y.txt': 'holds halfIQR in other upper and lower case', 'x_halfiqr_y.txt': 'holds halfIQR in other upper and lower case', 'x_0.5iqr_y.txt': 'holds 0.5IQR in other upper and lower case',
               'x_halfIQR_sd_y.txt': 'holds sd after halfIQR', 'x_0.5IQR_sd_y.txt': 'holds sd after 0.5IQR', 'x_0.5IQR_SD_y.txt': 'holds sd after 0.5IQR', 'a_sd_b_halfIQR_sd_1.txt': 'holds sd after halfIQR',
               'x_halfIQR_sd_y_halfIQR_full.txt': 'holds sd after halfIQR', 'x_0.5IQR_sd_y_0.5IQR_full.txt': 'holds sd after 0.5IQR'}

    def no(r, criterion, key, path, why, component='MSEC'):
        return t.loading(r, component, criterion, key, os.path.join(r.dir, path)) and 'the file name %s %s' % (os.path.basename(path), why) in r.failure and WORDS in r.failure and not halved(r)
    for i, (path, why) in enumerate(refused.items()):
        r = t.probe('name-refused-%d' % i, 'new', 'MSEC', one(path), [B])
        check(no(r, 'MSEC', KEY, path, why), 'a scale table %s ends the run: %s, and the message says which words are accepted' % (path, why), r.failure)
    # in Turkish the small letter of I is not i (issue 216)
    for path, why in (('x_0.5iqr_y_halfIQR.txt', 'holds both halfIQR and 0.5IQR'), ('x_halfiqr_y.txt', 'holds halfIQR in other upper and lower case')):
        d = t.fresh('name-turkish-' + path[:-4])
        r = t.java(d, t.JARS['new'][0], ['Issue24Probe', t.parameters(d, 'new', 'MSEC', one(path)(d)), B], ('-Dissue24.criterion=full',) + TURKISH)
        check(no(r, 'MSEC', KEY, path, why), 'a scale table %s ends the run in Turkish too: %s' % (path, why), r.failure)
    q = t.probe('name-refused-master', 'ref', 'MSEC', one('null_table_sd.txt'), [B])
    print('OBSERVED master, a scale table null_table_sd.txt: ' + seen(q))
    r = t.probe('name-median', 'new', 'MSEC', lambda d: dict(t.tables(d, ['MSEC']), MEANMSEC_PATH=write(d + '/x_0.5IQR_y.txt', read(d + '/MEANMSEC_PATH.txt'))), [B])
    q = t.probe('name-median-plain', 'new', 'MSEC', lambda d: t.tables(d, ['MSEC']), [B])
    check(r.status == 0 and r.scores and r.scores == q.scores and not halved(r), 'the name of a median table has no meaning, and it is never halved', seen(r) + str(r.scores) + str(q.scores))
    r = t.tool('name-pre', 'new', 'FEMC', lambda d: dict(t.tables(d, ['FEMC', 'MSEC']), **one('MSEC_full.txt')(d)), 'DataMining.RunMiner', ARGS, (), 'MSEC')
    check(r.status == 1 and 'for the preliminary criterion MSEC cannot be loaded: %s = %s/MSEC_full.txt, because the file name MSEC_full.txt holds none' % (KEY, r.dir) in r.failure and WORDS in r.failure and not [f for f in t.files(r.dir) if 'top' in f], 'a preliminary criterion whose scale table has another name: refused in the same way', r.failure)
    for word, (_, _, crit, _) in t.OTHER.items():
        key = t.keys_of(word)[1]
        for path, why in (('column.txt', 'holds none of the words'), ('x_halfIQR_0.5IQR.txt', 'holds both')):
            r = t.probe('name-%s-%s' % (word, path[:3]), 'new', crit, lambda d: dict(t.columns(d, word), **{key: write(os.path.join(d, path), read(t.named(d, key)))}), [B], edits=t.with_data(word))
            check(no(r, crit, key, path, why, word), '%s: a scale table %s ends the run in the same way' % (word, path), r.failure)
    r = t.probe('name-missing', 'new', 'MSEC', lambda d: dict(t.tables(d, ['MSEC']), **{KEY: d + '/not_there.txt'}), [B])
    check(t.loading(r, 'MSEC', 'MSEC', KEY, r.dir + '/not_there.txt') and 'because the file name' not in r.failure, 'a table that is not there is refused as before, and its name is not blamed', r.failure)


def without():
    print('== 6. Criteria without calibration ==')
    for n in ('MSEC', 'KENDALLC', 'FEMC'):
        nonull, key = t.C[n][1], t.C[n][3]
        a = t.probe('nonull-%s' % n, 'new', nonull, lambda d: {}, [t.B43, t.B34])
        b = t.probe('nonull-%s' % n, 'ref', nonull, lambda d: {}, [t.B43, t.B34])
        check(a.status == b.status == 0 and len(a.scores) == 2 and a.scores == b.scores, nonull + ' without tables: the scores of master', seen(a) + seen(b))
        c = t.probe('nonull-%s-name' % n, 'new', nonull, lambda d: dict(t.tables(d, [n]), **{key: write(d + '/other.txt', '1\n')}), [t.B43, t.B34])
        check(c.status == 0 and c.scores == a.scores, nonull + ' with a scale table whose name says nothing: the table is not needed and ends nothing', seen(c))
        # loaded, but no criterion is calibrated with it (issue 215)
        old = lambda d: scaled(t.tables(d, [n]), '0.5IQR_%s.txt', 1.0)
        e = t.probe('nonull-%s-old' % n, 'new', nonull, old, [t.B43, t.B34])
        check(e.status == 0 and e.scores == a.scores and re.search(r'(?m)^load\w+Nulls sd \d+\t\d+$', e.out) is not None and not halved(e), nonull + ' with an old scale table: it is loaded, no line says that it is halved, and the scores stay', seen(e) + str(halved(e)))
        f, g = scoring('nonull-%s-pre' % n, 'new', nonull, old, [t.B43], 'pre', pre=t.C[n][0]), scoring('nonull-%s-calibrated' % n, 'new', t.C[n][0], old, [t.B43], 'full')
        check(f.status == g.status == 0 and f.scores == g.scores and len(f.scores) == 1 and f.scores != a.scores[:1] and said(f, [key]), '%s with the preliminary criterion %s and an old scale table: the preliminary score is calibrated with half of it, and one line says so' % (nonull, t.C[n][0]), seen(f) + str(halved(f)))
    # a preliminary criterion is scored with the tables of the full one (issue 12), so the table of MSEC is in use for MSER
    r = scoring('nonull-MSEC-pre-MSER', 'new', 'MSECnonull', lambda d: scaled(t.tables(d, ['MSEC', 'MSER']), '0.5IQR_%s.txt', 1.0), [t.B43], 'pre', pre='MSER')
    (m, s), slot = t.pair('MSEC', 4, 3), t.C['MSER'][4]
    check(r.status == 0 and len(r.scores) == 1 and abs(t.numbers(r.scores[0][1])[slot] - 0.5 - math.atan((t.numbers(r.scores[0][2])[slot] - m) / (s / 2)) / math.pi) < 1e-12 and said(r, ['SDMSEC_PATH', 'SDMSER_PATH']),
          'MSECnonull with the preliminary criterion MSER and old scale tables: the preliminary score is calibrated with the table of MSEC, and a line names each of the two', seen(r) + str(r.scores) + str(halved(r)))
    r = t.probe('calibrated-MSEC-pre-nonull', 'new', 'MSEC', lambda d: scaled(t.tables(d, ['MSEC']), '0.5IQR_%s.txt', 1.0), [t.B43], 'MSECnonull')
    check(r.status == 0 and said(r, ['SDMSEC_PATH']), 'MSEC with the preliminary criterion MSECnonull and an old scale table: one line names the table', seen(r) + str(halved(r)))

    def loaded(name, side, criterion, paths_of):
        d = t.fresh(name + '-' + side)
        return t.java(d, t.JARS[side][0], ['Issue40Probe', 'loaded', t.parameters(d, side, criterion, paths_of(d), None, t.with_data('TF'))])
    old, new, ref = results(three(loaded, 'loaded-unused', lambda d: dict(t.tables(d, ['MSEC']), **t.columns(d, 'TF')), criterion='MSECnonull'))
    lines = lambda r: [l for l in r.out.split('\n') if l.startswith('LOADED [[')]
    check(old.status == 0 and len(lines(old)) == 1 and 'null' not in lines(old)[0] and lines(old) == lines(new) == lines(ref) and not halved(old), 'MSECnonull with old scale tables of MSEC and TF: what is loaded is half of them, as with the new ones and on master with the halves, and no line is written', seen(old) + str(halved(old)) + str([l[:120] for r in (old, new, ref) for l in lines(r)]))
    for full, pre in (('MAXTF', 'MSEC'), ('MSEC', 'MAXTF')):
        r = scoring('column-%s-%s' % (full, pre), 'new', full, lambda d: scaled(dict(t.tables(d, ['MSEC']), **t.columns(d, 'TF')), '0.5IQR_%s.txt', 1.0), [t.B43], 'full', t.with_data('TF'), pre=pre)
        check(r.status == 0 and said(r, ['SDMSEC_PATH', 'SDTF_PATH']), 'the full criterion %s and the preliminary one %s with old scale tables: a line names each of the two' % (full, pre), seen(r) + str(halved(r)))
    # the tables with one column are loaded whenever they are given
    others = lambda d: dict(t.tables(d, ['MSEC']), **{k: v for w in t.OTHER for k, v in t.columns(d, w).items()})
    e = t.probe('columns-unused', 'new', 'MSEC', lambda d: scaled(others(d), '0.5IQR_%s.txt', 1.0), [t.B43], edits=t.with_data(*t.OTHER))
    f = t.probe('columns-unused-none', 'new', 'MSEC', lambda d: scaled(t.tables(d, ['MSEC']), '0.5IQR_%s.txt', 1.0), [t.B43])
    check(e.status == f.status == 0 and e.scores and e.scores == f.scores and all('load%sNulls /' % w in e.out for w in ('Inter', 'Feat', 'TF')) and said(e, ['SDMSEC_PATH']), 'MSEC with old tables of MSEC, TF, feat and inter: the line names the table of MSEC only', seen(e) + str(halved(e)))
    a, b = (t.tool('nonull-search', s, 'MSECnonull', lambda d: {}, 'DataMining.RunMiner', ARGS) for s in ('new', 'ref'))
    check(a.status == b.status == 0 and len(top(a)) == 3 and top(a) == top(b), 'a search without calibration: trajectory and rankings of master', seen(a) + seen(b))
    a = t.probe('unused-name', 'new', 'MSEC', lambda d: dict(t.tables(d, ['MSEC', 'FEMC']), SDFEMC_PATH=write(d + '/other.txt', '1\n')), [t.B43])
    b = t.probe('unused-name-none', 'new', 'MSEC', lambda d: t.tables(d, ['MSEC']), [t.B43])
    check(a.status == 0 and a.scores and a.scores == b.scores, 'a scale table of another component, whose name says nothing: it is not needed and ends nothing', seen(a) + seen(b))


# ------------------------------------------------------------------ from MakeNull to a score

SIZES = (('IMIN = 2 ', 'IMIN = 3 '), ('IMAX = 10 ', 'IMAX = 6 '), ('JMIN = 2 ', 'JMIN = 3 '), ('JMAX = 8 ', 'JMAX = 6 '))
FLOW = 'MSEC_KENDALLC_FEMC_feat'


def average(d, side, prefix, tasks='3', nulls='nulls', out='avg', properties=(), more=()):
    os.makedirs(os.path.join(d, out))
    logs = os.path.join(d, 'logs-' + out)
    os.makedirs(logs)
    a = [t.JAVA, *properties, '-cp', t.JARS[side][0], 'DataMining.InterPolateNulls', nulls + '/', out + '/' + prefix + '_', '-prefix', prefix, *(['-tasks', tasks] if tasks else []), *more]
    p = subprocess.run(a, cwd=d, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=120)
    write(logs + '/stdout.log', p.stdout)
    write(logs + '/stderr.log', p.stderr)
    return p


def smooth(d, prefix, where='avg', side='new', vectors=True, sizes='3,6,3,6'):
    script = 'library("fields")\nset.seed(759820)\nsource("%s")\nsetwd("%s")\n' % (t.JARS[side][1], os.path.join(d, where))
    script += 'tpsSmooth1D("%s_",3,6, usePseudo=T)\n' % prefix if vectors else ''
    script += 'tpsSmooth("%s_",%s,usePseudo=T, useLog=F)\n' % (prefix, sizes)
    p = subprocess.run([os.path.join(os.environ['R_HOME'], 'bin', 'R'), '--vanilla'], input=script, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=300)
    write(os.path.join(d, 'smooth-%s.log' % where), p.stdout)
    return p


def makes(name, prefix, sides):
    """Null tasks with the seeds 1, 2, 3, each by the jar of its side"""
    d = t.fresh(name)
    jobs = [t.POOL.submit(makenull, d, s, FLOW, str(i + 1), '%s_%d' % (prefix, i + 1), 'nulls') for i, s in enumerate(sides)]
    ends = [j.result().status for j in jobs]
    check(ends == [0, 0, 0], '%s: the three null tasks end with status 0' % name, ends)
    return d


def flow():
    print('== 7. MakeNull, InterPolateNulls, the smoothing, a scored block ==')
    keys = {'MSEC': ('MEANMSEC_PATH', 'SDMSEC_PATH'), 'KENDALLC': ('MEANKENDC_PATH', 'SDKENDALLC_PATH'), 'FEMC': ('MEANFEMC_PATH', 'SDFEMC_PATH'), 'FEAT': ('MEANFEAT_PATH', 'SDFEAT_PATH')}
    for prefix in ('fx', 'fx_sd_y'):
        ds, scores = {}, {}
        for kind, side, word in (('new', 'new', 'halfIQR'), ('old', 'ref', '0.5IQR')):
            d = ds[kind] = makes('flow-%s-%s' % (kind, prefix), prefix, [side] * 3)
            p = average(d, 'new', prefix)
            want = sorted('%s_%s_%s_raw.txt' % (prefix, c, w) for c in keys for w in ('median', word))
            check(p.returncode == 0 and sorted(os.listdir(d + '/avg')) == want, '%s tables, data name %s: InterPolateNulls writes the averages, with %s in the names' % (kind, prefix, word), '%s %s %s' % (p.returncode, os.listdir(d + '/avg'), p.stderr[-300:]))
            p = average(d, 'new', prefix, out='turkish', properties=TURKISH)
            same = {f: read(d + '/turkish/' + f) for f in os.listdir(d + '/turkish')} == {f: read(d + '/avg/' + f) for f in os.listdir(d + '/avg')}
            check(p.returncode == 0 and same and len(os.listdir(d + '/turkish')) == 8, '%s tables, data name %s: InterPolateNulls writes the same averages in Turkish (issue 216)' % (kind, prefix), '%s %s %s' % (p.returncode, os.listdir(d + '/turkish'), p.stderr[-300:]))
            q = smooth(d, prefix)
            fulls = sorted(f for f in os.listdir(d + '/avg') if f.endswith('_full.txt'))
            check(q.returncode == 0 and fulls == [f.replace('_raw.txt', '_full.txt') for f in want], '%s tables, data name %s: the smoothed tables have %s in their names too' % (kind, prefix, word), '%s %s %s' % (q.returncode, fulls, q.stdout[-300:]))
            paths = {k: '%s/avg/%s_%s_%s_full.txt' % (d, prefix, c, w) for c, ks in keys.items() for k, w in zip(ks, ('median', word))}
            r = scores[kind] = scoring('flow-score-%s-%s' % (kind, prefix), 'new', FLOW, lambda _: paths, [t.B43, '1,2,3/1,2,3,5'], 'full', SIZES + t.with_data('feat'))
            check(r.status == 0 and len(r.scores) == 2 and all(sum(x != 0 for x in t.numbers(s[1])) == 4 for s in r.scores) and len(halved(r)) == (4 if kind == 'old' else 0), '%s tables, data name %s: two blocks are scored, and %s' % (kind, prefix, 'the four old scale tables are halved' if kind == 'old' else 'nothing is halved'), seen(r) + str(halved(r)))
        n, o = ds['new'] + '/avg/' + prefix, ds['old'] + '/avg/' + prefix
        wrong = [c for c in keys if read('%s_%s_median_raw.txt' % (n, c)) != read('%s_%s_median_raw.txt' % (o, c)) or read('%s_%s_median_full.txt' % (n, c)) != read('%s_%s_median_full.txt' % (o, c))]
        check(not wrong, 'data name %s: the averaged and smoothed medians have the same bytes on both ways' % prefix, wrong)
        wrong = [(c, w) for c in keys for w in [halves('%s_%s_0.5IQR_raw.txt' % (o, c), '%s_%s_halfIQR_raw.txt' % (n, c), 1e-14)] if w]
        # the tasks are added up in the order in which the directory lists them, so the last bit can differ
        check(not wrong, 'data name %s: the averaged new scale is half of the old, to 14 digits' % prefix, wrong)
        flat = lambda f: [float(x) for x in read(f).split()]
        wrong = [c for c in keys for a, b in [(flat('%s_%s_0.5IQR_full.txt' % (o, c)), flat('%s_%s_halfIQR_full.txt' % (n, c)))] if len(a) != len(b) or not a or max(abs(x / 2 - y) / y for x, y in zip(a, b)) > 2e-3]
        check(not wrong, 'data name %s: the smoothed new scale is half of the old one, within 0.2 percent' % prefix, wrong)
        # both vectors: with a feature criterion the first holds the raw values and the second the calibrated ones (issue 22)
        near = [abs(x - y) for a, b in zip(scores['new'].scores, scores['old'].scores) for v in (1, 2) for x, y in zip(t.numbers(a[v]), t.numbers(b[v]))]
        check(near and max(near) < 2e-3, 'data name %s: the scores of the two ways agree within 0.002' % prefix, near)
        # half the scale: tan(pi * (p - 1/2)) of every calibrated value is twice that of master with the same old tables
        q = scoring('flow-score-master-%s' % prefix, 'ref', FLOW, lambda _: {k: '%s/avg/%s_%s_%s_full.txt' % (ds['old'], prefix, c, w) for c, ks in keys.items() for k, w in zip(ks, ('median', '0.5IQR'))}, [t.B43], 'full', SIZES + t.with_data('feat'))
        pairs = [(x, y) for a, b in zip(q.scores, scores['old'].scores) for x, y in zip(t.numbers(a[2]), t.numbers(b[2])) if x or y]
        wrong = [(x, y) for x, y in pairs if not (0 < x < 1 and 0 < y < 1 and abs(0.5 + math.atan(2 * math.tan(math.pi * (x - 0.5))) / math.pi - y) < 1e-9)]
        check(len(pairs) == 4 and not wrong, 'data name %s: with the old tables every calibrated value is that of a Cauchy distribution with half the scale of master' % prefix, seen(q) + str(wrong or pairs))
        print('OBSERVED master, the first block with the old tables, data name %s: %s; now %s' % ((prefix,) + tuple([round(x, 4) for x in t.numbers(s.scores[0][2]) if x] if s.scores else seen(s) for s in (q, scores['old']))))

    print('== 8. Tables of both kinds are not averaged and not smoothed together ==')
    d = makes('mixed-tasks', 'fx', ['new', 'ref', 'new'])
    p = average(d, 'new', 'fx')
    names_ = [f for f in os.listdir(d + '/nulls') if '_0.5IQR_' in f or '_halfIQR_' in f]
    check(p.returncode == 2 and not os.listdir(d + '/avg') and MIXED in p.stderr and len(names_) == 12 and all(f in p.stderr for f in names_) and 'Traceback' not in p.stderr and 'Exception' not in p.stderr,
          'one of three tasks is from master: status 2, no average, and the names of all scale tables of both kinds', '%s %s' % (p.returncode, p.stderr[-900:]))
    lists = [m.split(', ') for m in re.findall(r'(?:interquartile range|half of it): \[([^\]]*)\]', p.stderr)]
    check(len(lists) == 2 and all(l == sorted(l) for l in lists), 'the same: the names of each kind are in order', lists)
    check('table_form' not in p.stderr, 'the same: both kinds have the same table_form in their reports, so the names are what tells them apart', p.stderr[-600:])
    forms = {re.search(r'(?m)^table_form\t(\d+)$', read(f)).group(1) if re.search(r'(?m)^table_form\t(\d+)$', read(f)) else None for f in glob.glob(d + '/nulls_out/*')}
    check(forms == {'1'}, 'the reports of the old and the new tasks have table_form 1', forms)
    # one kind for one criterion and the other for another
    d = makes('mixed-criteria', 'fx', ['new'] * 3)
    for f in glob.glob(d + '/nulls/*_FEMC_halfIQR_*'):
        os.rename(f, f.replace('halfIQR', '0.5IQR'))
    p = average(d, 'new', 'fx')
    check(p.returncode == 2 and not os.listdir(d + '/avg') and MIXED in p.stderr and 'expr_FEMC_0.5IQR_' in p.stderr and 'expr_MSEC_halfIQR_' in p.stderr, 'each criterion has tables of one kind, and the directory of both: refused too', '%s %s' % (p.returncode, p.stderr[-600:]))
    d = makes('missing-scale', 'fx', ['new'] * 3)
    os.remove(glob.glob(d + '/nulls/fx_2_*_FEMC_halfIQR_*')[0])
    p = average(d, 'new', 'fx')
    check(p.returncode == 2 and 'there is no halfIQR table of FEMC for seed 2' in p.stderr, 'a missing scale table is named with the word of the directory', p.stderr[-400:])
    # the averages: the smoothing keeps to one kind
    new = glob.glob(t.WORK + '/runs/flow-new-fx/avg/*_raw.txt')
    old = glob.glob(t.WORK + '/runs/flow-old-fx/avg/*_0.5IQR_raw.txt')
    for case, extra, vectors in (('two-way', 'FEMC', False), ('one-row', 'FEAT', True), ('two-way with vectors', 'MSEC', True)):
        d = t.fresh('mixed-smoothing-' + case.replace(' ', '-'))
        os.makedirs(d + '/avg')
        for f in new + [f for f in old if '_%s_' % extra in f]:
            shutil.copy(f, d + '/avg')
        q = smooth(d, 'fx', vectors=vectors)
        check(q.returncode != 0 and not glob.glob(d + '/avg/*_full.txt') and MIXED in q.stdout and 'fx_%s_0.5IQR_raw.txt' % extra in q.stdout and 'fx_KENDALLC_halfIQR_raw.txt' in q.stdout,
              'the smoothing with averages of both kinds (%s): R ends with an error that names them, and no smoothed table is left' % case, '%s %s' % (q.returncode, q.stdout[-500:]))
    d = t.fresh('smoothing-of-two-runs')
    os.makedirs(d + '/avg')
    for f in new:
        shutil.copy(f, d + '/avg')
    for f in glob.glob(t.WORK + '/runs/flow-old-fx/avg/*_raw.txt'):
        shutil.copy(f, d + '/avg/other_' + os.path.basename(f))
    q = smooth(d, 'fx')
    check(q.returncode == 0 and len(glob.glob(d + '/avg/fx_*_full.txt')) == 8, 'old averages of another prefix beside them do not count', '%s %s' % (q.returncode, q.stdout[-300:]))
    # a scale at or below zero, in a table with the new name
    sizes = [2, 3, 5, 8, 12, 17, 23, 30, 38, 40]
    e = 'NaN\t' + '\t'.join(map(str, sizes)) + '\n' + ''.join('%d\t%s\n' % (x, '\t'.join(repr(0.3 * math.exp(-(x + g) / 5) + 1e-9 * math.exp(-(x + g) / 60)) for g in sizes)) for x in sizes)
    for word in ('halfIQR', '0.5IQR'):
        d = t.fresh('scale-below-zero-' + word)
        write(d + '/avg/fx_MSEC_%s_raw.txt' % word, e)
        write(d + '/avg/fx_MSEC_median_raw.txt', e)
        q = smooth(d, 'fx', vectors=False, sizes='2,40,2,40')
        check(q.returncode != 0 and not glob.glob(d + '/avg/*_full.txt') and 'fx_MSEC_%s_raw.txt: ' % word in q.stdout and 'smoothed values are at or below zero' in q.stdout,
              'a smoothed %s table with a value at or below zero is refused by the smoothing' % word, '%s %s' % (q.returncode, q.stdout[-500:]))

    # a task whose only table is a median table that -crits does not ask for: its report is not one without tables
    d = makes('passed-by', 'fx', ['new'] * 3)
    r = makenull(d, 'new', 'FEMC', '4', 'fx_4', 'nulls')
    os.remove(d + '/nulls/fx_4_abs000_expr_FEMC_halfIQR_4.txt')
    for language, properties in (('English', ()), ('Turkish', TURKISH)):
        p = average(d, 'new', 'fx', None, out=language, properties=properties, more=('-crits', 'MSEC_KENDALLC'))
        check(r.status == p.returncode == 0 and len(os.listdir(d + '/' + language)) == 4, 'InterPolateNulls in %s, a fourth task with a median table of another criterion only: it is passed by' % language, '%s %s' % (p.returncode, p.stderr[-400:]))


def checker():
    print('== 9. check_smoothed_tables.py takes both names ==')
    tool = os.path.join(HERE, '..', 'issue24_smoothing', 'check_smoothed_tables.py')
    for kind, word in (('new', 'halfIQR'), ('old', '0.5IQR')):
        d = t.fresh('checker-' + kind)
        for f in glob.glob(t.WORK + '/runs/flow-%s-fx/avg/*.txt' % kind):
            shutil.copy(f, d)
        run = lambda: subprocess.run([sys.executable, tool, d], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120)
        p = run()
        lines = [l for l in p.stdout.split('\n') if '_%s_full.txt' % word in l]
        check(p.returncode == 0 and len(lines) == 4, 'the smoothed tables named %s are looked at and are ok' % word, '%s %s' % (p.returncode, p.stdout[-600:]))
        f = d + '/fx_MSEC_%s_full.txt' % word
        rows = read(f).split('\t', 1)
        write(f, '-0.001\t' + rows[1])
        p = run()
        lines = [l for l in p.stdout.split('\n') if 'fx_MSEC_%s_full.txt' % word in l]
        check(p.returncode == 1 and lines and 'SCALE<=0' in lines[0], 'one value below zero in a table named %s is found' % word, '%s %s' % (p.returncode, lines or p.stdout[-600:]))


# ------------------------------------------------------------------ MAKflow

CLASSES = {'MAKflow': 'DataMining.MAKflow', 'v1': 'DataMining.MAKflow_v1', 'Cori': 'DataMining.MAKflow_Cori_SLURM_v3', 'JBEI v2': 'DataMining.MAKflow_JBEI_SLURM_v2'}


def level(name, side, cls, words, data='expr_main', level=7, label=J, more={}, properties=()):
    """One level of one variant, on smoothed tables with these words in the names of the scale tables; more: {path: text}, other files of the workspace"""
    d = t.workspace(name, side, label, PLAIN)
    base = os.path.join(d, 'level5.1')
    for f in os.listdir(base):
        if '_0.5IQR_' in f or '_halfIQR_' in f:
            for w in words:
                shutil.copy(os.path.join(base, f), os.path.join(base, re.sub('0[.]5IQR|halfIQR', w, f) + '.new'))
            os.remove(os.path.join(base, f))
    for f in os.listdir(base):
        os.rename(os.path.join(base, f), os.path.join(base, f.replace('expr_main', data).replace('.new', '')))
    for w in (d, d + '/level1.1'):
        for f in os.listdir(w):
            if f.startswith('expr_main') and data != 'expr_main':
                os.rename(os.path.join(w, f), os.path.join(w, f.replace('expr_main', data)))
    for f in os.listdir(d + '/level6.1'):
        os.rename(d + '/level6.1/' + f, d + '/level6.1/' + f.replace('expr_main', data))
    for f, text in more.items():
        os.makedirs(os.path.dirname(os.path.join(d, f)), exist_ok=True)
        write(os.path.join(d, f), text)
    write(d + '/flow.txt', 'R = %s\nstart = %d\nstop = %d\ndata = %s.txt\ncrit = %s\nrefine = y\nrunminer_param = %s/template.txt\nlocalpath = %s/\nworkspace = %s\nabs = 0,0,0\nimin = 3\nimax = 6\njmin = 3\njmax = 6\nnsamp = 4\nmaxnulljobs = 3\n'
          % (t.JARS[side][1], level, level, data, label, d, os.path.dirname(d), os.path.basename(d)))
    r = t.java(d, t.JARS[side][0], [CLASSES[cls], '-parameters', 'flow.txt'] + (['-stdout', 'n'] if cls in ('MAKflow', 'JBEI v2') else []), properties, timeout=60)
    r.written = {}
    for f in sorted(glob.glob(d + '/level7_iter1.1/**/*parameters.txt', recursive=True) + glob.glob(d + '/level7*/**/*param*', recursive=True) + glob.glob(d + '/level15.1/**/*parameters.txt', recursive=True)):
        if os.path.isfile(f) and not r.written:
            r.written = {m[0]: os.path.basename(m[1]) for m in re.findall(r'(?m)^((?:MEAN|SD)[A-Z]*_PATH) = ([^#\n]*?) *#', read(f)) if m[1]}
    r.errors = [l for l in r.out.split('\n') if l.startswith('ERROR: ') and 'account and/or ' not in l]
    return r


def makflow():
    global PLAIN
    print('== 10. MAKflow and its older variants find the scale table under both names ==')
    PLAIN = read(os.path.join(t.F11, 'params_main.template.txt')).replace('__OUTDIR__', t.WORK).replace('__FIXDIR__', t.F11).replace('__RMETHODS__', t.JARS['new'][1])
    os.makedirs(os.path.join(t.WORK, 'flow'), exist_ok=True)
    jobs = {(c, w): t.POOL.submit(level, 'names-%s-%s' % (c.replace(' ', '-'), '-'.join(w) or 'none'), 'new', c, w) for c in CLASSES for w in (('halfIQR',), ('0.5IQR',), ('halfIQR', '0.5IQR'), ())}
    for (c, w), j in jobs.items():
        r = j.result()
        got = {k: r.written.get(k, '') for k in ('SDMSEC_PATH', 'SDKENDALLC_PATH', 'SDFEMC_PATH')}
        if len(w) == 1:
            check(r.status == 0 and all(v.endswith('_%s_%s_full.txt' % (n, w[0])) for v, n in zip(got.values(), THREE)), '%s, tables named %s: the parameter file of level 7 names them' % (c, w[0]), seen(r) + str(got) + str(r.errors) + r.err[-300:])
        elif w:
            check(r.status == 1 and not r.written and any('There are two scale tables for one component: ' in e and '_halfIQR_full.txt' in e and '_0.5IQR_full.txt' in e for e in r.errors), '%s, tables with both names in one place: the flow ends with status 1 and names two of them' % c, seen(r) + str(got) + str(r.errors))
        else:
            check(r.status == 1 and not r.written and any('null files' in e for e in r.errors), '%s, no scale table: the flow ends as before' % c, seen(r) + str(got) + str(r.errors))
    print('== 11. A data name with one of the words ends the flow before the null runs ==')
    jobs = {(c, n): t.POOL.submit(level, 'data-%s-%s' % (c.replace(' ', '-'), n), 'new', c, ('halfIQR',), n, 2) for c in CLASSES for n in ('ex_halfIQR_y', 'ex_0.5IQR_y', 'exhalfiqr', 'ex_sd_y')}
    for (c, n), j in jobs.items():
        r = j.result()
        stop = [e for e in r.errors if 'Please rename the data file ' in e]
        tasks = [f for f in glob.glob(r.dir + '/level2*/**/*', recursive=True) + glob.glob(r.dir + '/*null*') if os.path.isfile(f)]
        if n == 'ex_sd_y':
            check(not stop, '%s, data name %s: not refused for its name' % (c, n), str(r.errors))
        else:
            check(r.status == 1 and len(stop) == 1 and n in stop[0] and not tasks, '%s, data name %s: status 1 at the start, a message to rename the data file, and no null task is written' % (c, n), seen(r) + str(r.errors) + str(tasks[:3]))
    # a flow that makes no null tasks, and one without calibration, go on
    nonull = '_'.join(n + 'nonull' for n in THREE)
    jobs = {(c, what): t.POOL.submit(level, 'data-%s-%s' % (c.replace(' ', '-'), what.replace(' ', '-')), 'new', c, ('0.5IQR',), 'ex_0.5IQR_y', *more)
            for c in CLASSES for what, more in (('start at level 3', (3,)), ('start at level 7', (7,)), ('start at level 8', (8,)), ('all nonull', (2, nonull)), ('nonull as a word', (2, 'SPEARMAN_nonull')), ('nonull and noninvert', (2, 'MSECnonull_noninvert')))}
    for (c, what), j in jobs.items():
        r = j.result()
        stop = [e for e in r.errors if 'Please rename the data file ' in e]
        if what == 'start at level 3':
            # level 3 runs the null tasks that an earlier run has written
            check(r.status == 1 and len(stop) == 1 and 'LEVEL 3' not in r.out, '%s, data name ex_0.5IQR_y, %s: status 1 before the null tasks are run' % (c, what), seen(r) + str(r.errors))
            continue
        check(not stop, '%s, data name ex_0.5IQR_y, %s: not refused for its name' % (c, what), str(r.errors))
        if what == 'start at level 7':
            check(r.status == 0 and r.written.get('SDMSEC_PATH', '').startswith('ex_0.5IQR_y_nulls_') and r.written['SDMSEC_PATH'].endswith('MSEC_0.5IQR_full.txt'), '%s, old tables of such data: the parameter file of level 7 names them' % c, seen(r) + str(r.written) + str(r.errors))
    print('== 12. Null tasks made again in the workspace of an earlier run ==')
    P = 'expr_main_nulls_abs000_g3_6_e3_6_n4_'
    raw = lambda *w: {'level2.1/files_of_interest/%s_%d_MSEC_%s_%d.txt' % (P, i, x, i): '1\n' for x in w for i in (1, 2, 3)}
    averaged = lambda *w: {'level4.1/%sMSEC_%s_raw.txt' % (P, x): '1\n' for x in w}
    jobs = {(c, l, w): t.POOL.submit(level, 'again-%s-%d-%s' % (c.replace(' ', '-'), l, '-'.join(w)), 'new', c, w[:1] if l == 5 else ('0.5IQR',), 'expr_main', l, J, files(*w))
            for c in CLASSES for l, files in ((4, raw), (5, averaged)) for w in (('0.5IQR', 'halfIQR'), ('halfIQR',), ('0.5IQR',))}
    for (c, l, w), j in jobs.items():
        r = j.result()
        two = [e for e in r.errors if 'There are scale tables of two kinds in ' in e]
        where = 'level 4, null tables' if l == 4 else 'level 5, averaged tables'
        if len(w) == 1:
            check(not two, '%s, %s with %s only: not refused for two kinds' % (c, where, w[0]), str(r.errors))
        elif (c, l) == ('MAKflow', 5):
            check(r.status == 1 and any('Level 5 smooths the averaged tables of this run and no others' in e for e in r.errors), '%s, %s of both kinds: the flow ends with status 1' % (c, where), seen(r) + str(r.errors))
        else:
            made = glob.glob(r.dir + ('/level4.1/*' if l == 4 else '/level5.0/*'))
            check(r.status == 1 and len(two) == 1 and '_halfIQR_' in two[0] and '_0.5IQR_' in two[0] and not made, '%s, %s of both kinds: the flow ends with status 1, names one of each, and nothing is averaged or smoothed' % (c, where), seen(r) + str(r.errors) + str(made))
    # old tables that were put aside in the same directory, which InterPolateNulls does not read either
    files = dict(raw('halfIQR'), **{'level2.1/files_of_interest/%s_1_MSEC_0.5IQR_1.txt.bak' % P: '1\n', 'level2.1/files_of_interest/old_0.5IQR_tables/%s_1_MSEC_0.5IQR_1.txt' % P: '1\n'})
    jobs = {c: t.POOL.submit(level, 'aside-%s' % c.replace(' ', '-'), 'new', c, ('0.5IQR',), 'expr_main', 4, J, files) for c in CLASSES}
    for c, j in jobs.items():
        r = j.result()
        check('LEVEL 4' in r.out and not [e for e in r.errors if 'There are scale tables of two kinds in ' in e], '%s, level 4, old tables as .bak and in a directory of their own: not refused for two kinds' % c, seen(r) + str(r.errors))
    # a word in the name of the data, which the median tables have too, is not that of a table
    for w, other in (('halfIQR', '0.5IQR'), ('0.5IQR', 'halfIQR')):
        data = 'ex_%s_y' % other
        files = {'level2.1/files_of_interest/%s_%d_MSEC_%s_%d.txt' % (P.replace('expr_main', data), i, x, i): '1\n' for x in ('median', w) for i in (1, 2, 3)}
        jobs = {c: t.POOL.submit(level, 'data-word-%s-%s' % (c.replace(' ', '-'), w), 'new', c, ('0.5IQR',), data, 4, J, files) for c in CLASSES}
        for c, j in jobs.items():
            r = j.result()
            check('LEVEL 4' in r.out and not [e for e in r.errors if 'There are scale tables of two kinds in ' in e], '%s, level 4, data name %s and only tables named %s: not refused for two kinds' % (c, data, w), seen(r) + str(r.errors))
    # averaged tables of one kind are smoothed under their own name, old ones too
    whole = 'NaN\t3\t4\t5\t6\n' + ''.join('%d\t%s\n' % (x, '\t'.join(repr(0.3 * math.exp(-(x + g) / 5)) for g in range(3, 7))) for x in range(3, 7))
    jobs = {(c, w): t.POOL.submit(level, 'smooth-%s-%s' % (c.replace(' ', '-'), w), 'new', c, (), 'expr_main', 5, J, {'level4.1/%s%s_%s_raw.txt' % (P, n, k): whole for n in THREE for k in ('median', w)})
            for c in CLASSES for w in ('halfIQR', '0.5IQR')}
    for (c, w), j in jobs.items():
        r = j.result()
        made = sorted(os.path.basename(f)[len(P):] for f in glob.glob(r.dir + '/level5.1/*IQR_full.txt'))
        check(r.status == 0 and made == sorted('%s_%s_full.txt' % (n, w) for n in THREE), '%s, level 5, averaged tables named %s: they are smoothed under this name' % (c, w), seen(r) + str(made) + str(r.errors))
    print('== 13. Smoothed tables of an earlier run (issue 214), and tables that no miner run can use (issue 217) ==')
    raws = lambda w: {'level4.1/%s%s_%s_raw.txt' % (P, n, k): whole for n in THREE for k in ('median', w)}
    another = {'level5.1/other_nulls_MSEC_%s_full.txt' % w: '1\n' for w in ('halfIQR', '0.5IQR')}
    jobs = {(c, now, before): t.POOL.submit(level, 'earlier-%s-%s-%s' % (c.replace(' ', '-'), now, before), 'new', c, (before,), 'expr_main', 5, J, dict(raws(now), **another))
            for c in CLASSES for now in ('halfIQR', '0.5IQR') for before in ('halfIQR', '0.5IQR')}
    for (c, now, before), j in jobs.items():
        r = j.result()
        two = [e for e in r.errors if 'There are scale tables of two kinds in ' in e]
        smoothed = sorted(os.path.basename(f)[len(P):] for f in glob.glob(r.dir + '/level5.1/' + P + '*_full.txt') if read(f) != read(os.path.join(t.WORK, ('median' if '_median_' in f else 'halfIQR') + '.txt')))
        scales = {f.split('_')[-2] for f in glob.glob(r.dir + '/level5.1/' + P + '*IQR_full.txt')}
        what = '%s, level 5, averaged tables named %s and smoothed ones of an earlier run named %s' % (c, now, before)
        if now == before or c == 'MAKflow':
            check(r.status == 0 and not r.errors and smoothed == sorted('%s_%s_full.txt' % (n, k) for n in THREE for k in ('median', now)) and scales == {now}, what + ': the new ones take their place', seen(r) + str(r.errors) + str(smoothed) + str(scales))
        else:
            check(r.status == 1 and len(two) == 1 and '/level4.1/%sMSEC_%s_raw.txt' % (P, now) in two[0] and re.search(r'/level5\.1/%s\w+_%s_full\.txt' % (P, re.escape(before)), two[0]) is not None and not smoothed and scales == {before} and not glob.glob(r.dir + '/level5.0/*'),
                  what + ': the flow ends with status 1 before the smoothing, names one of each, and the earlier ones stay', seen(r) + str(r.errors) + str(smoothed) + str(scales))
    jobs = {(c, w): t.POOL.submit(level, 'both-words-%s-%s' % (c.replace(' ', '-'), w), 'new', c, (w,), 'ex_%s_y' % other) for c in CLASSES for w, other in (('halfIQR', '0.5IQR'), ('0.5IQR', 'halfIQR'))}
    for (c, w), j in jobs.items():
        r = j.result()
        check(r.status == 1 and not r.written and len(r.errors) == 1 and re.search(r'No miner run can use the scale table \S+_%s_full\.txt, because the file name \S+ holds both halfIQR and 0\.5IQR: ' % re.escape(w), r.errors[0]) is not None and WORDS in r.errors[0],
              '%s, level 7, a data name with the other word and tables named %s: the flow ends with status 1 and the message of the miner, and writes no parameter file' % (c, w), seen(r) + str(r.errors) + str(r.written))
    r = level('both-words-none', 'new', 'MAKflow', (), 'ex_0.5IQR_y')
    check(r.status == 1 and len(r.errors) == 1 and 'null files' in r.errors[0], 'MAKflow, level 7, a data name with one of the words and no scale table: the message says that the table is missing', seen(r) + str(r.errors))
    jobs = {w: t.POOL.submit(level, 'level-15-%s' % '-'.join(w), 'new', 'MAKflow', w, 'expr_main', 15) for w in (('halfIQR',), ('0.5IQR',), ('halfIQR', '0.5IQR'))}
    for w, j in jobs.items():
        r = j.result()
        got = [r.written.get(k, '') for k in ('SDMSEC_PATH', 'SDKENDALLC_PATH', 'SDFEMC_PATH')]
        if len(w) == 1:
            check(r.status == 0 and got == ['%s%s_%s_full.txt' % (P, n, w[0]) for n in THREE], 'MAKflow, level 15, tables named %s: the parameter file names them' % w[0], seen(r) + str(got) + str(r.errors) + r.err[-300:])
        else:
            check(r.status == 1 and not r.written and any('There are two scale tables for one component: ' in e for e in r.errors), 'MAKflow, level 15, tables with both names: the flow ends with status 1', seen(r) + str(got) + str(r.errors))
    jobs = {(c, n): t.POOL.submit(level, 'turkish-%s-%s' % (c.replace(' ', '-'), n), 'new', c, ('halfIQR',), n, 2, properties=TURKISH) for c in CLASSES for n in ('exhalfiqr', 'ex_0.5iqr_y')}
    for (c, n), j in jobs.items():
        r = j.result()
        check(r.status == 1 and len([e for e in r.errors if 'Please rename the data file ' in e and n in e]) == 1, '%s in Turkish, data name %s: status 1 and the message to rename the data file (issue 216)' % (c, n), seen(r) + str(r.errors))


def main():
    r = t.java(t.fresh('names'), t.JARS['new'][0], ['Issue24Labels'])
    t.LABELS = [l.split(' ')[2] for l in r.out.split('\n') if l.startswith('LABEL ')][::2]
    for n, a in (('median', 0.4), ('halfIQR', 0.1)):
        t.table(os.path.join(t.WORK, n + '.txt'), a, 0.01, genes=4, experiments=4)
    for part in (make_null, score, programs, once, names, without, flow, checker, makflow):
        try:
            part()
        except Exception as e:  # a part that cannot be finished on a jar is a failed check, and the others still run
            check(False, 'the part %s could not be finished' % part.__name__, repr(e))
    print('ISSUE40 HALF IQR TOTAL pass=%d fail=%d' % (t.passed, t.failed), flush=True)
    return 1 if t.failed else 0


if __name__ == '__main__':
    sys.exit(main())
