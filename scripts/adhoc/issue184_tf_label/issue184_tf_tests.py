# Date: 2026-12-30
# Issue: realmarcin/MAK #184 (the label of a criterion decides whether a search includes the TF
#        score), #187 and #198 (BootBlocks goes by its own criterion), #197 (the scoring tools ask
#        for the TF map and the gene labels only for a criterion with MAXTF) and #199 (messages).
# Purpose: The tests that issue184_tf_run_tests.sh starts. Every case is a run of a MAK class in a JVM
#          of its own, with real R and the Miner.R under test. The reference jar is master before this
#          change. The helpers and the fixtures are those of the issue 24 tests.
# Inputs:  environment variables ISSUE24_*, set by the runner.
# Outputs: standard output: PASS, FAIL and OBSERVED lines and a total; ISSUE24_WORK/ with a
#          directory per case.
# Usage:   through issue184_tf_run_tests.sh
import glob
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'issue24_missing_calibration'))
import issue24_calibration_tests as t  # noqa: E402

J, JTF = 'MSEC_KENDALLC_FEMC', 'MSEC_KENDALLC_FEMC_MAXTF'
THREE = ['MSEC', 'KENDALLC', 'FEMC']
SIX = ['MAXTF', 'KENDALL_FEM_MAXTF', JTF, J + '_inter_MAXTF', J + '_feat_MAXTF', J + '_inter_feat_MAXTF']
MINERS = {'Miner': 'DataMining.RunMiner', 'MinerFast': 'Issue54FastRun'}
ARGS = ['-param', 'params.txt', '-debug', '0']
MAP = t.with_data('TF')
UNUSED_BY = 'the TF map is not used for the criterion %s, because its label has no MAXTF: TFTARGETMAP_PATH = '
UNUSED = 'the TF map is not used, because no criterion of the run has MAXTF in its label: TFTARGETMAP_PATH = '
check, seen = t.check, t.seen
READ = 'read TFtargetmap '


def beside(name, change):
    """The fixture data in a directory of their own, changed, and the edit of the parameter file that reads them"""
    d = os.path.join(t.WORK, name)
    if not os.path.isdir(d):
        shutil.copytree(t.FIX, d)
        change(d)
    return (('EXPR_DATA_PATH = %s/expr_main.txt ' % t.FIX, 'EXPR_DATA_PATH = %s/expr_main.txt ' % d),)


def no_labels():
    return beside('no-labels', lambda d: os.remove(os.path.join(d, 'expr_main_geneids.txt')))


def map_at(path):
    return (('TFTARGETMAP_PATH =  #', 'TFTARGETMAP_PATH = %s #' % path),)


def refused(r, criterion, what):
    """A tool that stops before it scores: status 1, one line that names the criterion and what is missing, and no result"""
    return r.status == 1 and len(r.failures) == 1 and not [f for f in top(r) if f != 'blocks_two.txt'] and 'criterion %s' % criterion in r.failure and 'MAXTF' in r.failure and what in r.failure


def plain(d):
    return t.tables(d, THREE)


def whole(d):
    return dict(t.tables(d, THREE), **t.columns(d, 'TF'))


def stages(seq, moves=None):
    return (('RUN_SEQUENCE = sS ', 'RUN_SEQUENCE = %s ' % seq),) + ((('MAXMOVES = {60,60} ', 'MAXMOVES = {%d,%d} ' % (moves, moves)),) if moves else ())


def search(name, side, miner, full, pre, paths, edits):
    return t.POOL.submit(t.tool, name, side, full, paths, MINERS[miner], ARGS, (), pre, edits)


def top(r):
    return {f: x for f, x in t.outputs(r.dir).items() if 'failed' not in f}


def same(a, b):
    return a.status == b.status == 0 and len(top(a)) >= 3 and top(a) == top(b)


def rows(r, word='_toplist.txt'):
    """The blocks in the output files of a search: (block, preliminary score, full score, TF score, stage)"""
    out = []
    for f in sorted(glob.glob(os.path.join(r.dir, '*' + word))):
        for line in t.read(f).split('\n')[1:]:
            c = line.split('\t')
            if len(c) > 20:
                out.append((c[2], float(c[4]), float(c[5]), float(c[15]), c[-4]))
    return out


def lines(r, text):
    return [x for x in r.out.split('\n') if text in x]


def no_map(r, label, pre=False):
    return (r.status == 1 and len(r.failures) == 1 and 'stage=loading the null tables; ' in r.failure and not [f for f in top(r) if not f.startswith('blocks_')]
            and 'the %scriterion %s is asked for with MAXTF, and there is no TF map: TFTARGETMAP_PATH = (not given)' % ('preliminary ' if pre else '', label) in r.failure)


def flags():
    print('== 1. Every label: whether the criteria of the parameters include TF ==')
    d = t.fresh('flags')
    t.parameters(d, 'new', J, {}, J)
    r = t.java(d, t.JARS['new'][0], ['Issue184Flags', 'params.txt', 'map.txt', str(t.number(JTF)), str(t.number(J))])
    got = [l.split(' ')[1:] for l in r.out.split('\n') if l.startswith('FLAG ')]
    n = len(t.LABELS)
    check(r.status == 0 and len(got) == n * 40, 'the flags of %d labels were read' % n, seen(r) + str(len(got)))
    has = lambda k: str('MAXTF' in t.LABELS[int(k) - 1]).lower()
    for way, what in (('run', 'the reader of a run'), ('template', 'the reader for templates'), ('copy', 'the copy of the parameters'), ('setCrit', 'setCrit'), ('setCrit-full', 'setCrit with one criterion for both')):
        for m in ('map', 'no-map'):
            wrong = [g for g in got if g[0] == way and g[1] == m and g[4:] != [has(g[2]), has(g[3])]]
            check(len(got) > 0 and not wrong, '%s, %s: a criterion includes TF when its label has MAXTF, and only then' % (what, {'map': 'with a TF map', 'no-map': 'without one'}[m]), '%d wrong, first %s' % (len(wrong), wrong[:2]))


def table():
    print('== 2. The table of the issue, and a TF map that is not used ==')
    nogenes = os.path.join(t.WORK, 'nogenes')
    os.makedirs(nogenes)
    for f in ('expr_main.txt', 'expr_main.Rdata'):
        shutil.copy(os.path.join(t.FIX, f), nogenes)
    unnamed = (('EXPR_DATA_PATH = %s/expr_main.txt ' % t.FIX, 'EXPR_DATA_PATH = %s/expr_main.txt ' % nogenes),)
    gone = (('TFTARGETMAP_PATH =  #', 'TFTARGETMAP_PATH = no-such-map.txt #'),)
    one = lambda d: t.without(whole(d), 'SDTF_PATH')
    garbage = lambda d: dict(whole(d), MEANTF_PATH=t.write(os.path.join(nogenes, 'garbage.txt'), 'no\nnumber\n'), SDTF_PATH=d + '/no-such-file.txt')
    for name in MINERS:
        j = {}
        for side in ('new', 'ref'):
            j['row1', side] = search('row1-' + name, side, name, J, 'MSECnonull', plain, ())
            j['row3', side] = search('row3-' + name, side, name, JTF, JTF, whole, MAP)
            j['genes1', side] = search('genes1-' + name, side, name, J, 'MSECnonull', plain, unnamed)
        j['row2', 'ref'] = search('row2-' + name, 'ref', name, J, 'MSECnonull', whole, MAP)
        for k, paths, edits in (('row2', whole, MAP), ('no TF table', plain, MAP), ('one TF table', one, MAP), ('TF tables that cannot be read', garbage, MAP), ('a map that is not there', whole, gone), ('no gene labels', plain, MAP + unnamed)):
            j[k, 'new'] = search(k.replace(' ', '-') + '-' + name, 'new', name, J, 'MSECnonull', paths, edits)
        j = {k: v.result() for k, v in j.items()}
        a, b = j['row1', 'new'], j['row1', 'ref']
        check(same(a, b) and not lines(a, UNUSED), name + ', no map and no MAXTF: the search of master', seen(a) + seen(b))
        r = j['row2', 'new']
        check(same(r, a) and len(rows(r)) > 3 and len(lines(r, UNUSED)) == 1, name + ', a TF map and no MAXTF: the search without a map, and one line that the map is not used', seen(r) + str(rows(r)))
        q = rows(j['row2', 'ref'])
        print('OBSERVED master, %s, a TF map and no MAXTF: first block %.4f with TF %.4f, last block %s' % (name, q[0][2], q[0][3], q[-1][0]))
        for k in ('no TF table', 'one TF table', 'TF tables that cannot be read', 'a map that is not there'):
            r = j[k, 'new']
            check(same(r, a) and len(lines(r, UNUSED)) == 1, '%s, a TF map, no MAXTF and %s: the same search' % (name, k), seen(r))
        r = j['no gene labels', 'new']
        check(same(r, j['genes1', 'new']) and same(r, j['genes1', 'ref']), name + ', a TF map, no MAXTF and a matrix without a file of gene labels: the search without a map', seen(r) + seen(j['genes1', 'new']))
        a, b = j['row3', 'new'], j['row3', 'ref']
        check(same(a, b) and rows(a)[0][3] > 0 and not lines(a, UNUSED), name + ', MAXTF in both labels, with map and tables: the search of master', seen(a) + seen(b))


def every_stage():
    print('== 3. Every stage of both miners: each criterion includes TF by its own label ==')
    pairs = [(f, p) for f in (J, JTF) for p in (J, JTF)]
    word = {J: 'none', JTF: 'TF'}
    j, ref = {}, {}
    for name in MINERS:
        # p and r after another stage: the block of the plateau and of the random flood is scored like a starting block
        for q in 'sbmnopr' if name == 'Miner' else 'sbmnpr':
            Q = q.upper()
            for seq in (q, Q, q + Q, Q + q) if q not in 'pr' else ('s' + q,):
                # Two moves are enough for one stage. The limit is for the whole search, and a stage after the limit
                # proposes nothing, so two stages get a limit that the first does not reach.
                edits = stages(seq, 2 if len(seq) == 1 else 60)
                for f, p in pairs:
                    c = 'stage-%s-%s%s-%s-%s' % (name, 'then'.join('up' + x if x.isupper() else 'low' + x for x in seq), '', word[f], word[p])
                    j[name, seq, f, p] = search(c, 'new', name, f, p, whole, edits + MAP)
                    if f == p:
                        ref[name, seq, f] = search(c, 'ref', name, f, p, plain if f == J else whole, edits + (() if f == J else MAP))
    j, ref = {k: v.result() for k, v in j.items()}, {k: v.result() for k, v in ref.items()}
    # the score of every block that a search met, by master, with a criterion and a map that agree
    alone = {(name, f): search('alone-%s-%s' % (name, f), 'new', name, f, p, whole, MAP + stages('s', 2)) for name in MINERS for f, p in (('MAXTF', 'MSECnonull'), (J, 'MAXTF'))}
    alone = {k: v.result() for k, v in alone.items()}
    blocks = sorted({x[0] for r in list(j.values()) + list(alone.values()) for w in ('_toplist.txt', '_top100.txt') for x in rows(r, w)})

    def scores(name, criterion, paths, edits):
        d = t.fresh(name)
        t.parameters(d, 'ref', criterion, paths(d), criterion, edits)
        return t.java(d, t.JARS['ref'][0], ['Issue184Score', 'params.txt'] + blocks)

    a, b, c = scores('scores-none', J, plain, ()), scores('scores-TF', JTF, whole, MAP), scores('scores-raw', 'MSECnonull', lambda d: {}, ())
    score, tf, raw = {}, {}, {}
    for x, y, z in zip(a.scores, b.scores, c.scores):
        v, w = t.numbers(x[1]), t.numbers(y[1])
        tf[x[0]], raw[x[0]] = w[9], t.numbers(z[2])[1]
        score[x[0], J] = (v[1] + v[2] + v[3]) / 3
        score[x[0], JTF] = score[x[0], J] / 2 + w[9] / 2
    check(len(blocks) > 10 and len(tf) == len(blocks) and min(tf.values()) > 0, 'master scored the %d blocks of the searches, with and without TF' % len(blocks), seen(a) + seen(b))
    near = lambda p, q: abs(p - q) < 1e-9
    met = {}
    for (name, seq, f, p), r in j.items():
        wrong = []
        # an accepted move writes its TF score into the row of the block before as well, on master too: only
        # the TF column of that row is wrong, its two scores are those of its own block
        met_blocks = [x[0] for x in rows(r)]
        after = {}
        for x, y in zip(met_blocks, met_blocks[1:]):
            after.setdefault(x, set()).add(y)
        for w in ('_toplist.txt', '_top100.txt'):
            for block, pre, full, x, stage in rows(r, w):
                # after an upper-case stage the preliminary criterion does not come back (issue 13)
                own = f if stage[0].isupper() or seq[0].isupper() else p
                if name == 'MinerFast' and f == own == JTF and x == 0 and near(pre, score[block, JTF]) and near(full, score[block, J] / 2):
                    continue  # the TF score of its candidates is 0 in the full score then, see below
                met.setdefault((name, stage[0], f, p), set()).add(block)
                if not (near(pre, score.get((block, own), 9)) and near(full, score.get((block, f), 9)) and any(near(x, tf.get(b, 9) if f == JTF else 0) for b in {block} | after.get(block, set()))):
                    wrong.append((w, stage, block, pre, full, x))
        back = len(seq) == 2 and seq[0].isupper()
        check(r.status == 0 and len(rows(r)) > 0 and not wrong, '%s, stages %s, full criterion %s TF and preliminary criterion %s TF: %s' % (
            name, seq, 'with' if f == JTF else 'without', 'with' if p == JTF else 'without',
            'after the upper-case stage the lower-case one ranks by the full criterion, as on master, and TF follows the label of that one (#13)' if back
            else 'every block is scored so, by the stage'), seen(r) + '%d wrong, first %s' % (len(wrong), wrong[:2]))
        if f == p:
            q = ref[name, seq, f]
            check(same(r, q), '%s, stages %s, both criteria %s TF: the search of master%s' % (name, seq, 'with' if f == JTF else 'without', '' if f == JTF else ' without a map'), seen(r) + seen(q))
    # An upper-case stage alone is the search with the full criterion in both places. MinerFast takes the TF
    # score of a candidate from the wrong slot when the two criteria are one, on master too: it is 0 and no
    # move is made. So such stages are only compared with master.
    for name in MINERS:
        for q in 'SBMNO' if name == 'Miner' else 'SBMN':
            for f, p in ((J, JTF), (JTF, J)):
                check(same(j[name, q, f, p], ref[name, q, f]), '%s, stage %s, only the %s criterion with TF: the search of master with the full criterion in both places' % (name, q, 'full' if f == JTF else 'preliminary'), seen(j[name, q, f, p]))
    # the rows of the second stage: the blocks it scored, or for p and r the block it made
    for name in MINERS:
        empty = [k[1:] for k, r in j.items() if k[0] == name and len(k[1]) == 2 and not [x for w in ('_toplist.txt', '_top100.txt') for x in rows(r, w) if x[4][0] == k[1][1]]]
        check(not empty, name + ': every second stage has blocks to compare', empty)
    for name in MINERS:
        few = [k[1:] for k, v in met.items() if k[0] == name and len(v) < (2 if k[1] not in 'pr' else 1) and not (name == 'MinerFast' and k[2] == JTF and (k[1].isupper() or k[3] == JTF))]
        check(not few, name + ': there were moves to compare in every stage and pair%s' % (', but for the stages of MinerFast that rank by a full criterion with TF' if name == 'MinerFast' else ''), few)
    for name in MINERS:
        # a batch stage leaves moves for the single one after it; after S there would be none left to make
        a, b = (search('back-%s' % name, side, name, J, 'MSECnonull', plain, stages('Bs', 8)).result() for side in ('new', 'ref'))
        low = [x for x in rows(a, '_top100.txt') if x[4][0] == 's']
        check(same(a, b) and len(low) > 1 and all(x[1] == x[2] for x in low), name + ', stages Bs, two criteria without TF and no map: the search of master, whose lower-case stage ranks by the full criterion (#13)', seen(a) + seen(b) + str(low[:3]))
    for (name, f), r in alone.items():
        # as in every search, the candidates are weighed by the components of the full criterion (issue 12), but for TF
        # with the components of an expression criterion around it, a TF score alone counts for a half; the starting block has its own score
        start, got = rows(r)[0], rows(r)[1:] + rows(r, '_top100.txt')
        wrong = [x for x in got if not near(x[1], raw[x[0]] if f == 'MAXTF' else tf[x[0]] / 2)]
        check(r.status == 0 and len(got) > 1 and not wrong and near(start[1], raw[start[0]] if f == 'MAXTF' else tf[start[0]]), '%s, full criterion %s and preliminary criterion %s: the candidates are ranked by the preliminary one' % (name, f, 'MSECnonull' if f == 'MAXTF' else 'MAXTF'), seen(r) + str(wrong[:3]) + str(got[:3]))


def refusals():
    print('== 4. MAXTF without a TF map ends the run at the start ==')
    j = {}
    for name in MINERS:
        for l in SIX:
            j[name, l, 'MSECnonull', 'no TF table'] = search('nomap-%s-%s' % (name, l), 'new', name, l, 'MSECnonull', plain, ())
        j[name, 'MSECnonull', JTF, 'no TF table'] = search('nomap-pre-' + name, 'new', name, 'MSECnonull', JTF, plain, ())
        for k in ('MEANTF_PATH', 'SDTF_PATH'):
            j[name, JTF, 'MSECnonull', 'only ' + k] = search('nomap-%s-%s' % (name, k), 'new', name, JTF, 'MSECnonull', lambda d, k=k: dict(plain(d), **{k: t.columns(d, 'TF')[k]}), ())
    j['RunMinerFast', JTF, 'MSECnonull', 'no TF table'] = t.POOL.submit(t.tool, 'nomap-RunMinerFast', 'new', JTF, plain, 'DataMining.RunMinerFast', ARGS, (), 'MSECnonull')
    for (name, f, p, what), r in j.items():
        r = r.result()
        pre = 'MAXTF' in p
        check(no_map(r, p if pre else f, pre), '%s, criterion %s and preliminary criterion %s, no TF map and %s: status 1, criterion and path named, no result' % (name, f, p, what), seen(r) + str(t.files(r.dir)))
    for name in MINERS:
        q = search('nomap-master-' + name, 'ref', name, JTF, 'MSECnonull', plain, stages('sS')).result()
        print('OBSERVED master, %s with MAXTF and no TF map: status %s, TF scores %s' % (name, q.status, sorted({x[3] for x in rows(q)})))
        r = search('notable-' + name, 'new', name, JTF, 'MSECnonull', plain, MAP).result()
        check(t.loading(r, 'TF', JTF, 'MEANTF_PATH', '(not given)') and 'one without MAXTF' in r.failure, name + ', MAXTF with a map and no TF table: refused as before, and the message says how to score without TF', seen(r))


def tools():
    print('== 5. The scoring tools: their own criterion decides, not those of the file ==')
    SB = ('DataMining.util.ScoreBlocks', ['-bic', 'blocks_trajectory.txt', '-param', 'params.txt', '-crits', None], ('blocks_trajectory.txt',))
    LM = ('DataMining.ListMergeMembers', ['-dir', 'blocks_groups.txt', '-crit', None, '-param', 'params.txt', '-out', 'merged.txt'], ('blocks_groups.txt',))
    PRE = ('DataMining.ListMergeMembersPreComputed',) + LM[1:]
    TREE = ('DataMining.TreeMergeMembers', ['tree_levels.txt', 'blocks_groups.txt', 'treeout', None, 'params.txt', '0.001'], ('tree_levels.txt', 'blocks_groups.txt'))
    j = {}
    for name, (main, args, inputs), limit in (('ScoreBlocks', SB, 150), ('ListMergeMembers', LM, 150), ('ListMergeMembersPreComputed', PRE, 150), ('TreeMergeMembers', TREE, 25)):
        for own in (J, JTF):
            a = [own if x is None else x for x in args]
            for side, paths, edits in (('new', whole, MAP), ('ref', plain if own == J else whole, () if own == J else MAP)):
                j[name, own, side] = t.POOL.submit(t.tool, 'tool-%s-%s' % (name, 'TF' if own == JTF else 'none'), side, 'MSECnonull', paths, main, a, inputs, 'MSECnonull', edits, limit)
    # two criteria in one run: the line about the map names the one without MAXTF
    a, b = (t.tool('tool-two', side, 'MSECnonull', whole, SB[0], [J + ',' + JTF if x is None else x for x in SB[1]], SB[2], 'MSECnonull', MAP) for side in ('new', 'ref'))
    check(a.status == b.status == 0 and top(b) and top(a) == top(b) and len(lines(a, UNUSED_BY % J)) == len(lines(a, 'the TF map is not used')) == 1,
          'ScoreBlocks with two criteria, the second with MAXTF: the results of master, and the line about the map names the first', seen(a) + seen(b) + str(lines(a, 'the TF map')))
    for (name, own, side), r in j.items():
        if side == 'new':
            r, q = r.result(), j[name, own, 'ref'].result()
            check(r.status == q.status and not r.failures and top(q) and top(r) == top(q) and len(lines(r, UNUSED_BY % J)) == len(lines(r, 'the TF map is not used')) == (own == J),
                  '%s with %s, a TF map, and a file whose criteria have no MAXTF: the results of master%s' % (name, own, ' without a map' if own == J else ''), seen(r) + seen(q) + str(t.files(r.dir)))


def boot():
    print('== 6. BootBlocks takes TF from the criterion of the file (issues 187 and 198) ==')
    # The labels in the matrix of the fixture are in quotes, and those of the TF map are read without. The
    # tool looked the genes up by the labels of the matrix (issue 190); one case is without the quotes.
    unquoted = beside('unquoted', lambda d: t.write(os.path.join(d, 'expr_main.txt'), t.read(os.path.join(t.FIX, 'expr_main.txt')).replace('"', '')))
    unnamed = no_labels()
    gone = os.path.join(t.WORK, 'no-such-map.txt')
    only = lambda key: lambda d: dict(plain(d), **{key: t.columns(d, 'TF')[key]})
    CASES = {'none': (J, plain, ()), 'map': (J, whole, MAP), 'map-no-tables': (J, plain, MAP), 'MEANTF': (J, only('MEANTF_PATH'), ()), 'SDTF': (J, only('SDTF_PATH'), ()),
             'TF': (JTF, whole, MAP), 'TF-no-map': (JTF, plain, ()), 'TF-MEANTF': (JTF, only('MEANTF_PATH'), ()), 'both-tables': (J, whole, ()),
             'TF-unquoted': (JTF, whole, MAP + unquoted), 'no-labels': (J, plain, unnamed), 'no-labels-map': (J, whole, MAP + unnamed),
             'TF-no-labels': (JTF, whole, MAP + unnamed), 'TF-map-gone': (JTF, whole, map_at(gone)), 'map-gone': (J, plain, map_at(gone))}
    # the tool scores with the full criterion only (issue 198): the preliminary one, its map and its tables do not matter
    PRE = {'pre-TF-no-map': (J, plain, (), JTF), 'pre-TF-no-tables': (J, plain, MAP, JTF), 'pre-TF': (J, whole, MAP, JTF), 'pre-TF-map-gone': (J, plain, map_at(gone), JTF), 'pre-MSER': (J, plain, (), 'MSER'),
           'pre-none-TF': (JTF, whole, MAP + unquoted, J)}
    # and these worked on master
    mean = lambda d: dict(plain(d), **t.tables(d, ['MEDCMEAN']))
    KEPT = {'kept-nonull': (J, plain, (), 'MSECnonull'), 'kept-part': ('KENDALLC', plain, (), 'MSEC'), 'kept-full-nonull': ('MSERnonull', plain, (), 'FEMC'), 'kept-pre-mean': (J, mean, (), 'MEDCMEAN'),
            'kept-mean': ('MEDCMEAN', mean, (), 'MSECnonull'), 'kept-USE_MEAN': (J, mean, (('USE_MEAN = false ', 'USE_MEAN = true '),), 'KENDALLC'), 'kept-TF': (JTF, whole, MAP + unquoted, 'MSECnonull')}
    j = {(k, side): t.POOL.submit(t.tool, 'boot-' + k, side, x[0], x[1], 'Issue184Ends', ['DataMining.BootBlocks', '-', 'blocks_two.txt', 'params.txt'], ('blocks_two.txt',), x[3] if len(x) > 3 else x[0], x[2], 90)
         for k, x in dict(CASES, **PRE, **KEPT).items() for side in ('new', 'ref')}
    j = {k: v.result() for k, v in j.items()}
    done = lambda r: [re.sub(r'^\.+', '', x) for x in r.out.split('\n') if re.match(r'\.*(ref1|done \d+\t[\d.]+\tratio)', x)] + [t.read(f) for f in sorted(glob.glob(r.dir + '/*_bootblocks.txt'))]
    good = done(j['none', 'ref'])
    check(len(good) == 5, 'master scores two blocks without TF, to compare with', seen(j['none', 'ref']) + str(good)[:300])
    for k, what in (('none', 'no map and no table'), ('map', 'a map and both tables'), ('map-no-tables', 'a map and no table'), ('MEANTF', 'only MEANTF_PATH'), ('SDTF', 'only SDTF_PATH')):
        check(done(j[k, 'new']) == good and not j[k, 'new'].failures, 'a criterion without MAXTF, %s: the results of master without TF' % what, seen(j[k, 'new']) + str(done(j[k, 'new']))[:300])
        if k != 'none':
            print('OBSERVED master, BootBlocks, %s: %s; %s' % (what, seen(j[k, 'ref'])[:200], done(j[k, 'ref'])[:1]))
    a, b = j['TF-unquoted', 'new'], j['TF-unquoted', 'ref']
    check(done(a) == done(b) and len(done(a)) == 5 and done(a)[0] != good[0] and not a.failures, 'MAXTF, map and both tables, a matrix without quotes: the results of master', seen(a) + seen(b) + str(done(a))[:300])
    r, q = j['TF', 'new'], j['TF', 'ref']
    check(done(r) == done(b) and not r.failures, 'MAXTF, map and both tables, a matrix with its labels in quotes: the same results (issue 190)', seen(r) + str(done(r))[:300])
    print('OBSERVED master, BootBlocks with MAXTF and a matrix with its labels in quotes: %s; %s' % (seen(q)[:330], done(q)[:1]))
    for k, what in (('no-labels', ''), ('no-labels-map', ', a TF map')):
        r = j[k, 'new']
        check(done(r) == good and not r.failures, 'a criterion without MAXTF%s, and no file of gene labels: the results of master without TF' % what, seen(r) + str(done(r))[:300])
    check(done(j['no-labels', 'ref']) == good, 'as master does without the file of gene labels', seen(j['no-labels', 'ref']))
    for k in ('TF-no-map', 'TF-MEANTF'):
        check(no_map(j[k, 'new'], JTF) and not done(j[k, 'new']), 'MAXTF and no map%s: refused at the start' % (', only MEANTF_PATH' if k == 'TF-MEANTF' else ''), seen(j[k, 'new']))
    q = j['TF-unquoted', 'ref']
    for k in PRE:
        r, m = j[k, 'new'], j[k, 'ref']
        want = done(q) if k == 'pre-none-TF' else good
        said = 1 if PRE[k][2] and PRE[k][0] == J else 0
        check(r.status == 0 and done(r) == want and not r.failures and len(lines(r, UNUSED_BY % J)) == len(lines(r, 'the TF map is not used')) == said, 'criterion %s and preliminary criterion %s, %s: the scores of the criterion alone%s' % (
            PRE[k][0], PRE[k][3], {'pre-TF-no-map': 'no map', 'pre-TF-no-tables': 'a map and no TF table', 'pre-TF-map-gone': 'a map that is not there', 'pre-MSER': 'no table of MSER'}.get(k, 'a map and its tables'), ', and a line says that the map is not used' if said else ''), seen(r) + str(done(r))[:200])
        print('OBSERVED master, BootBlocks, %s: %s; %s' % (k, seen(m)[:260], done(m)[:1]))
    for k, x in KEPT.items():
        r, m = j[k, 'new'], j[k, 'ref']
        check(r.status == m.status == 0 and len(done(m)) == 5 and done(r) == done(m), 'criterion %s and preliminary criterion %s%s: scored on master, and the output is the same' % (x[0], x[3], ', USE_MEAN true' if 'USE' in k else ''), seen(r) + seen(m) + str(done(r))[:200])
    r = j['map-gone', 'new']
    check(done(r) == good and not r.failures and len(lines(r, UNUSED_BY % J)) == 1, 'a criterion without MAXTF and a map that is not there: the results of master without TF', seen(r))
    for k, what in (('TF-no-labels', 'expr_main_geneids.txt'), ('TF-map-gone', 'TFTARGETMAP_PATH = ' + gone)):
        check(refused(j[k, 'new'], JTF, what) and not done(j[k, 'new']), 'MAXTF, map and tables, but %s: refused, and the message names it' % ('no file of gene labels' if 'labels' in k else 'the map is not there'), seen(j[k, 'new']))
    r = j['both-tables', 'new']
    check(r.status == 1 and 'null tables of TF are given, and no data: TFTARGETMAP_PATH = (not given)' in r.failure and not done(r) and j['both-tables', 'ref'].status == 1, 'both tables and no map: refused at the start, as on master', seen(r))


def second_file():
    print('== 7. A criterion with TF, and no TF map loaded: no score of zero ==')
    j = {}
    for first, second in ((J, JTF), (JTF, JTF), (J, J)):
        for side in ('new', 'ref'):
            d = t.fresh('twice-%s-%s-%s' % ('TF' if first == JTF else 'none', 'TF' if second == JTF else 'none', side))
            for n, c in (('one', first), ('two', second)):
                os.makedirs(os.path.join(d, n))
                t.parameters(os.path.join(d, n), side, c, whole(d), c, MAP)
            j[first, second, side] = t.POOL.submit(t.java, d, t.JARS[side][0], ['Issue184Twice', 'one/params.txt', 'two/params.txt'])
    j = {k: v.result() for k, v in j.items()}
    said = lambda r: 'the criterion %s is scored with TF, and no TF map is loaded' % JTF in r.failure
    results = lambda r, n: {f: x for f, x in t.outputs(os.path.join(r.dir, n)).items() if 'failed' not in f}
    # the second search goes on with the random numbers of the first and may try the directions in another
    # order, so that the rankings can hold other candidates; it accepts the same moves
    path = lambda r, n: [x for f, x in results(r, n).items() if f.endswith('_toplist.txt')]
    r, q = j[J, JTF, 'new'], j[J, JTF, 'ref']
    check(r.status == 1 and len(r.failures) == 1 and said(r) and len(results(r, 'one')) == 3 and not results(r, 'two') and 'skipped: ' not in r.out.split('SECOND')[-1],
          'a miner that reads a second file, with MAXTF, after one without: it ends with status 1 and says that no map is loaded', seen(r) + str(t.files(r.dir + '/two')))
    print('OBSERVED master, the same: %s, %d files of the second run' % (seen(q), len(results(q, 'two'))))
    for c in (J, JTF):
        r = j[c, c, 'new']
        check(r.status == 0 and not r.failures and len(results(r, 'two')) == 3 and path(r, 'two') == path(r, 'one') and (c == J or results(r, 'two') == results(j[c, c, 'ref'], 'two')),
              'two files %s MAXTF: both searches are made' % ('with' if c == JTF else 'without'), seen(r))


def flows():
    print('== 8. MAKflow with a TF file ==')
    template = t.read(os.path.join(t.F11, 'params_main.template.txt')).replace('__OUTDIR__', t.WORK).replace('__FIXDIR__', t.F11).replace('__RMETHODS__', t.JARS['new'][1])
    # flow writes "crit = LABEL"; a second line in the label gives the preliminary criterion
    for pre in (None, J, JTF):
        w = {side: t.flow('tf-pre-%s' % {None: 'not-given', J: 'none', JTF: 'TF'}[pre], side, JTF + ('' if pre is None else '\nprecrit = ' + pre), template, keep=True) for side in ('new', 'ref')}
        for k in (7, 15):
            got = {}
            for side in ('new', 'ref'):
                # level 15 takes the matrix beside level1.1, and a miner with TF needs the gene labels beside the matrix
                work = w[side][k][4].split('/level')[0]
                for f in ('expr_main_geneids.txt', 'expr_main_expids.txt'):
                    shutil.copy(os.path.join(t.FIX, f), work)
                d = t.fresh('flow-%s-%d-%s' % (pre, k, side))
                p = re.sub(r'(?m)^RUN_SEQUENCE = [^#]*#', 'RUN_SEQUENCE = sS #', re.sub(r'(?m)^OUTDIR = [^#]*#', 'OUTDIR = %s/ #' % d, t.read(w[side][k][4])))
                t.write(d + '/params.txt', p)
                got[side] = t.java(d, t.JARS[side][0], ['DataMining.RunMiner', '-param', 'params.txt', '-debug', '0']), int(re.search(r'(?m)^PRECRIT_TYPE_INDEX = (\d+)', p).group(1))
            (r, a), (q, b) = got['new'], got['ref']
            want = t.number(pre or JTF)
            strip = lambda r: {f[f.index('RC_'):] if 'RC_' in f else f: v for f, v in t.outputs(r.dir).items()}
            low = [v for v in rows(r) if v[4][0] == 's'], [v for v in rows(q) if v[4][0] == 's']
            if pre == J:
                # what the preliminary criterion gives for the blocks, by master without a map
                d = t.fresh('flow-scores-%d' % k)
                p = re.sub(r'(?m)^(TFTARGETMAP|MEANTF|SDTF)_PATH = .*$', r'\1_PATH =  #', t.read(os.path.join(q.dir, 'params.txt')))
                p = re.sub(r'(?m)^CRIT_TYPE_INDEX = \d+', 'CRIT_TYPE_INDEX = %d' % want, re.sub(r'(?m)^OUTDIR = [^#]*#', 'OUTDIR = %s/ #' % d, p))
                t.write(d + '/params.txt', p)
                s = t.java(d, t.JARS['ref'][0], ['Issue184Score', 'params.txt'] + sorted({v[0] for v in low[0]}))
                plainly = {x[0]: sum(t.numbers(x[1])[1:4]) / 3 for x in s.scores}
                check(a == b == want and r.status == q.status == 0 and low[0] and low[1] and all(v[3] > 0 for v in low[0]) and low[0][0][1] != low[1][0][1]
                      and all(abs(v[1] - plainly.get(v[0], 9)) < 1e-9 for v in low[0]),
                      'level %d, a preliminary criterion without MAXTF: the file names it as before, and the lower-case stage ranks without TF' % k, seen(r) + seen(s) + str(plainly) + str(low))
            else:
                check(a == b == want and r.status == q.status == 0 and rows(r) and strip(r) == strip(q), 'level %d, preliminary criterion %s: the search of master' % (k, pre or 'not given, so the full one'), seen(r) + seen(q))


TOOLS = {'ScoreBlocks': ('DataMining.util.ScoreBlocks', '-', ['-bic', 'blocks_trajectory.txt', '-param', 'params.txt', '-crits', None], ('blocks_trajectory.txt',)),
         'ListMergeMembers': ('DataMining.ListMergeMembers', '-', ['-dir', 'blocks_groups.txt', '-crit', None, '-param', 'params.txt', '-out', 'merged.txt'], ('blocks_groups.txt',)),
         'ListMergeMembersPreComputed': ('DataMining.ListMergeMembersPreComputed', '-', ['-dir', 'blocks_groups.txt', '-crit', None, '-param', 'params.txt', '-out', 'merged.txt'], ('blocks_groups.txt',)),
         'TreeMergeMembers': ('DataMining.TreeMergeMembers', '-', ['tree_levels.txt', 'blocks_groups.txt', 'treeout', None, 'params.txt', '0.001'], ('tree_levels.txt', 'blocks_groups.txt')),
         'ScoreMergedPairs': ('DataMining.util.ScoreMergedPairs', None, ['overlap_pairs.txt', 'blocks_pairs.txt', os.path.join(t.F11, 'expr_main.txt'), 'params.txt'], ('overlap_pairs.txt', 'blocks_pairs.txt'))}


def scored(name, tool, side, own, paths, edits, more=()):
    """One run of a scoring tool with a criterion of its own, for a parameter file whose criteria have no MAXTF. It ends after its work."""
    main, label, args, inputs = TOOLS[tool]
    return t.POOL.submit(t.tool, 'own-%s-%s' % (tool, name), side, 'MSECnonull', paths, 'Issue184Ends', [main, label or own] + [own if x is None else x for x in args] + list(more), inputs, 'MSECnonull', edits, 90)


def tool_inputs():
    print('== 9. The scoring tools ask for the TF map and the gene labels only for a criterion with MAXTF (issue 197) ==')
    gone, folder, empty = os.path.join(t.WORK, 'no-such-map.txt'), os.path.join(t.WORK, 'a-directory'), t.write(os.path.join(t.WORK, 'empty-map.txt'), '')
    os.makedirs(folder)
    unnamed = no_labels()
    WITHOUT = {'map': (MAP, 'a TF map'), 'gone': (map_at(gone), 'a TF map that is not there'), 'unnamed-map': (MAP + unnamed, 'a TF map and no file of gene labels'),
               'unnamed-gone': (map_at(gone) + unnamed, 'neither'), 'unnamed': (unnamed, 'no TF map and no file of gene labels')}
    BAD = {'TF-gone': (map_at(gone), 'a TF map that is not there', 'TFTARGETMAP_PATH = ' + gone), 'TF-folder': (map_at(folder), 'a directory for the TF map', 'TFTARGETMAP_PATH = ' + folder),
           'TF-empty': (map_at(empty), 'an empty TF map', 'TFTARGETMAP_PATH = ' + empty), 'TF-unnamed': (MAP + unnamed, 'no file of gene labels', 'expr_main_geneids.txt')}
    j = {}
    for tool in TOOLS:
        for side in ('new', 'ref'):
            j[tool, 'good', side] = scored('good', tool, side, J, plain, ())
            j[tool, 'TF', side] = scored('TF', tool, side, JTF, whole, MAP)
            for k, (edits, _) in WITHOUT.items():
                j[tool, k, side] = scored(k, tool, side, J, plain, edits)
            for k, (edits, _, _) in BAD.items():
                j[tool, k, side] = scored(k, tool, side, JTF, whole, edits)
        j[tool, 'TF-no-map', 'new'] = scored('TF-no-map', tool, 'new', JTF, plain, ())
    j = {k: v.result() for k, v in j.items()}
    for tool in TOOLS:
        good = j[tool, 'good', 'ref']
        check(good.status == 0 and top(good) and not good.failures, tool + ': master without a TF map gives results to compare with', seen(good) + str(t.files(good.dir)))
        for k, (_, what) in WITHOUT.items():
            r, q = j[tool, k, 'new'], j[tool, k, 'ref']
            said = 0 if k == 'unnamed' else 1
            check(r.status == 0 and not r.failures and top(r) == top(good) and not lines(r, READ) and len(lines(r, UNUSED_BY % J)) == len(lines(r, 'the TF map is not used')) == said,
                  '%s, a criterion without MAXTF, %s: the results without a map, and the map is not read' % (tool, what), seen(r) + str(t.files(r.dir)) + str(lines(r, 'TF map')))
            print('OBSERVED master, %s, %s: status %s, %s' % (tool, what, q.status, 'the same results' if top(q) == top(good) else 'other results' if top(q) else 'no results'))
        r, q = j[tool, 'TF', 'new'], j[tool, 'TF', 'ref']
        check(r.status == 0 and not r.failures and top(r) and len(lines(r, READ)) == 1 and not lines(r, 'the TF map is not used') and (top(r) == top(q) if tool != 'ScoreMergedPairs' else top(r) != top(good)),
              '%s with MAXTF, map and tables: %s, and the map is read once' % (tool, 'the results of master' if tool != 'ScoreMergedPairs' else 'results with TF'), seen(r) + seen(q) + str(lines(r, READ)))
        for k, (_, what, named) in BAD.items():
            r, q = j[tool, k, 'new'], j[tool, k, 'ref']
            check(refused(r, J, named), '%s with MAXTF and %s: status 1, one line that names it, no result' % (tool, what), seen(r) + str(t.files(r.dir)))
            print('OBSERVED master, %s with MAXTF and %s: %s, %s' % (tool, what, seen(q)[:200], 'results' if top(q) else 'no results'))
        check(no_map(j[tool, 'TF-no-map', 'new'], J), tool + ' with MAXTF and no TF map: refused as before', seen(j[tool, 'TF-no-map', 'new']))
    # several criteria in one run, and labels from another file
    for side in ('new', 'ref'):
        j['three', side] = t.POOL.submit(t.tool, 'own-three', side, 'MSECnonull', whole, TOOLS['ScoreBlocks'][0], [','.join((JTF, J, JTF)) if x is None else x for x in TOOLS['ScoreBlocks'][2]], TOOLS['ScoreBlocks'][3], 'MSECnonull', MAP)
        j['geneids', side] = scored('geneids', 'ScoreBlocks', side, JTF, whole, MAP + unnamed, ('-geneids', os.path.join(t.FIX, 'expr_main_geneids.txt')))
    r, q = j['three', 'new'].result(), j['three', 'ref'].result()
    check(r.status == q.status == 0 and top(q) and top(r) == top(q) and len(lines(r, READ)) == 1, 'ScoreBlocks with three criteria, two with MAXTF: the results of master, and the map is read once', seen(r) + seen(q) + str(lines(r, READ)))
    r, q = j['geneids', 'new'].result(), j['geneids', 'ref'].result()
    check(r.status == 0 and not r.failures and top(r) == top(j['ScoreBlocks', 'TF', 'ref']), 'ScoreBlocks with MAXTF, the gene labels given with -geneids and not beside the matrix: the same results', seen(r) + str(t.files(r.dir)))
    print('OBSERVED master, the same: %s, %s' % (seen(q), 'results' if top(q) else 'no results'))


def small():
    print('== 10. Small points (issue 199) ==')
    r = scored('MAXTF', 'ScoreBlocks', 'new', 'MAXTF', plain, ()).result()
    check(no_map(r, 'MAXTF'), 'ScoreBlocks with MAXTF alone and no TF map: the message names MAXTF and not a number', seen(r))
    d = t.fresh('small-new')
    t.parameters(d, 'new', J, plain(d))
    r = t.java(d, t.JARS['new'][0], ['Issue184Small', 'params.txt'])
    for c, name in ((-10, 'MAXTF'), (-11, '-11')):
        check(any('the criterion %s is scored with TF, and no TF map is loaded' % name in x for x in lines(r, 'GUARD %d ' % c)), 'a block scored with TF and no map, criterion number %d: the message says %s' % (c, name), seen(r) + str(lines(r, 'GUARD')))
    want = ['null null false', 'null TF true', 'TF null true', 'null none false', 'none TF true', 'none none false']
    check([x[9:] for x in lines(r, 'SCORESTF ')] == want, 'whether a run scores TF can be asked while a criterion is not set', seen(r) + str(lines(r, 'SCORESTF')))


def main():
    r = t.java(t.fresh('names'), t.JARS['new'][0], ['Issue24Labels'])
    t.LABELS = [l.split(' ')[2] for l in r.out.split('\n') if l.startswith('LABEL ')][::2]
    for n, a in (('median', 0.4), ('halfIQR', 0.1)):
        t.table(os.path.join(t.WORK, n + '.txt'), a, 0.01, genes=4, experiments=4)
    flags()
    table()
    every_stage()
    refusals()
    tools()
    boot()
    second_file()
    flows()
    tool_inputs()
    small()
    print('ISSUE184 TF LABEL TOTAL pass=%d fail=%d' % (t.passed, t.failed), flush=True)
    return 1 if t.failed else 0


if __name__ == '__main__':
    sys.exit(main())
