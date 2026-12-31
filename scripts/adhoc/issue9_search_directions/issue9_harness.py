# Date: 2026-12-31
# Issue: realmarcin/MAK #9, #30, #66, #67, #69 and #72.
# Purpose: what the search tests share: one run of a miner on a table of scores, and what the run did.
#          Everything is read from the files that MAK writes and from the calls to R, so that a build of
#          master can be tested in the same way.
# Inputs:  environment ISSUE9_JAR, ISSUE9_JRI, ISSUE9_JAVA, ISSUE9_CLASSES, ISSUE9_MINER, ISSUE9_WORK,
#          ISSUE9_RSCRIPT, set by the runner.
# Outputs: ISSUE9_WORK/NAME.MINER/ with the inputs, the outputs and the log of each run.
import concurrent.futures
import glob
import itertools
import os
import subprocess
import threading

E = os.environ
WORK = E['ISSUE9_WORK']
HERE = os.path.dirname(os.path.abspath(__file__))
MINERS = ('Miner', 'MinerFast')
POOL = concurrent.futures.ThreadPoolExecutor(max_workers=int(E.get('ISSUE9_JOBS', '6')))
LOCK = threading.Lock()
TIMEOUT = 90
PARAMETERS = """OUTDIR = ./ #
OUTPREFIX = t_ #
EXPR_DATA_PATH = expr.txt #
INTERACT_DATA_PATH =  #
FEAT_DATA_PATH =  #
R_DATA_PATH = expr.Rdata #
TRAJECTORY_PATH =  #
EXCLUDE_LIST_PATH =  #
R_METHODS_PATH = %(here)s/issue9_scores.R #
ANNOTATION_PATH =  #
TFTARGETMAP_PATH =  #
INIT_BLOCKS = %(start)s
N_BLOCK = %(N_BLOCK)s #
NOISE_LEVEL = 1.0 #
INITPA = %(INITPA)s #
INITPG = %(INITPG)s #
PA = %(PA)s #
PG = %(PG)s #
MAXMOVES = {%(MAXMOVES)s,30} #
SIZE_PRECRIT_LIST = 200 #
SIZE_PRECRIT_LIST_GENE =  #
SIZE_PRECRIT_LIST_EXP =  #
IMIN = %(IMIN)s #
IMAX = %(IMAX)s #
JMIN = %(JMIN)s #
JMAX = %(JMAX)s #
DATA_LEN_GENES = %(genes)s #
DATA_LEN_EXPS = %(exps)s #
PERCENT_ALLOWED_MISSING_GENES = 0.3 #
PERCENT_ALLOWED_MISSING_EXP = 0.3 #
PERCENT_ALLOWED_MISSING_IN_BLOCK = 0.2 #
TRUNCATE_DATA100 = false #
RANDOMIZE_BLOCKS = false #
RANDOMIZE_GENES = false #
RANDOMIZE_EXPS = false #
FIX_GENES = %(FIX_GENES)s #
FIX_EXPS = %(FIX_EXPS)s #
USE_RANDOM_SEED = false #
RANDOM_SEED = %(seed)s #
BATCH_DMETHOD = correlation #
BATCH_LINKMETHOD = complete #
CRIT_TYPE_INDEX = 198 #
PRECRIT_TYPE_INDEX = 198 #
FEATURE_INDICES = null #
GENE_SHAVE = false #
EXP_SHAVE = false #
GENE_GROW = %(GENE_GROW)s #
EXP_GROW = %(EXP_GROW)s #
WEIGH_EXPR = true #
USE_MEAN = false #
USE_ABS = 0,0,0 #
FRXN_SIGN = false #
OVERRIDE_SHAVING = %(OVERRIDE_SHAVING)s #
PLATEAU = false #
PLATEAU_PERC = 0.2 #
RANDOMFLOOD = false #
RANDOMFLOOD_PERC = 0.5 #
PBATCH = %(PBATCH)s #
BATCH_PERC = 0.4 #
RUN_SEQUENCE = %(sequence)s #
LIB_LOC =  #
EXCLUDE_OVERLAP_THRESHOLD = 1 #
MIN_NONMISSING_FOR_BATCH = 3 #
DEBUG = 0 #
CHECKSUM_SEED = -1 #
"""
DEFAULTS = dict(N_BLOCK=1, INITPA=1, INITPG=1, PA=0.51, PG=0.53, MAXMOVES=60, IMIN=2, IMAX=20, JMIN=2, JMAX=20, FIX_GENES='false',
                FIX_EXPS='false', seed=20261231, GENE_GROW='false', EXP_GROW='false', OVERRIDE_SHAVING='false', PBATCH='0.2')


def name(block):
    return ','.join(map(str, block[0])) + '/' + ','.join(map(str, block[1]))


def block(text):
    g, e = text.split('/')
    return tuple(sorted(int(x) for x in g.split(','))), tuple(sorted(int(x) for x in e.split(',')))


def subsets(n):
    return [c for k in range(1, n + 1) for c in itertools.combinations(range(1, n + 1), k)]


def matrix(genes, exps, missing=()):
    """Numbers without a pattern, the same in every run; the cells in missing are NA"""
    x = 7
    rows = []
    for g in range(1, genes + 1):
        row = []
        for e in range(1, exps + 1):
            x = (x * 1103515245 + 12345) % 2147483648
            row.append(None if (g, e) in missing else round(x / 2147483648 * 4 - 2, 3))
        rows.append(row)
    return rows


class Run:
    """One finished run: starts is a list of trajectories, a trajectory a list of (block, move, score, stage)"""

    def __init__(self, directory, status, out):
        self.dir, self.status, self.out = directory, status, out
        self.starts = []
        for path in sorted(glob.glob(os.path.join(directory, 't_*toplist.txt')), key=os.path.getmtime):
            rows = [x.rstrip('\n').split('\t') for x in open(path)][1:]
            self.starts.append([(block(r[2]), r[3], float(r[5]), r[21] if len(r) > 21 else '') for r in rows if len(r) > 5])
        self.moves = self.starts[-1] if self.starts else []
        log = os.path.join(directory, 'calls.log')
        self.calls = [x.split() for x in open(log)] if os.path.exists(log) else []
        self.scored = [block(c[1]) for c in self.calls if c[0] == 'S']
        self.draws = [(float(c[1]), int(c[2])) for c in self.calls if c[0] == 'D']
        self.batches = [(c + [''])[:6] for c in self.calls if c[0] == 'B']
        self.stages = [x for x in out.splitlines() if x.startswith('end of ')]

    @property
    def last(self):
        return self.moves[-1] if self.moves else None

    def seen(self):
        path = ' '.join('%s %dx%d %.4f' % (m[1], len(m[0][0]), len(m[0][1]), m[2]) for m in self.moves)
        return 'status %s; %d starts; %s; last %s; %s' % (self.status, len(self.starts), path[:420], name(self.last[0]) if self.last else None, ' | '.join(self.stages)[:500])


def run(case, miner, score, start, sequence, genes=7, exps=6, data=None, walltime=0, env=None, **changes):
    """Runs one miner on the scores given by the function score(genes, experiments)"""
    d = os.path.join(WORK, '%s.%s' % (case, miner))
    os.makedirs(d)
    data = data or matrix(genes, exps)
    with open(os.path.join(d, 'expr.txt'), 'w') as f:
        f.write('\t'.join(['ids'] + ['e%d' % (j + 1) for j in range(exps)]) + '\n')
        for i, row in enumerate(data):
            f.write('\t'.join(['g%d' % (i + 1)] + ['NA' if v is None else repr(v) for v in row]) + '\n')
    os.makedirs(os.path.join(d, 'src'))
    os.rename(os.path.join(d, 'expr.txt'), os.path.join(d, 'src', 'expr.txt'))
    subprocess.run([E['ISSUE9_RSCRIPT'], '--vanilla', E['ISSUE9_RDATA'], 'src/expr.txt', '.'], cwd=d, check=True, stdout=subprocess.DEVNULL)
    es = subsets(exps)
    with open(os.path.join(d, 'scores.txt'), 'w') as f:
        for g in subsets(genes):
            left = ','.join(map(str, g)) + '/'
            f.write(''.join('%s%s\t%s\n' % (left, ','.join(map(str, e)), ('%.6f' % score(g, e)).replace('nan', 'NaN')) for e in es))
    starts = start if isinstance(start, list) else [start]
    text = '{%s} #' % name(starts[0]) if len(starts) == 1 else '{ #two starting blocks\n%s\n}\n#a line the reader passes over' % '\n'.join(name(s) for s in starts)
    p = dict(DEFAULTS, **changes)
    with open(os.path.join(d, 'params.txt'), 'w') as f:
        f.write(PARAMETERS % dict(p, here=HERE, start=text, genes=genes, exps=exps, sequence=sequence))
    e = dict(E, ISSUE9_MINER_R=E['ISSUE9_MINER'], ISSUE9_TABLE=os.path.join(d, 'scores.txt'), ISSUE9_LOG=os.path.join(d, 'calls.log'), **(env or {}))
    cmd = [E['ISSUE9_JAVA'], '-Xmx1G', '-Djava.library.path=' + E['ISSUE9_JRI'], '-cp', ':'.join([E['ISSUE9_CLASSES'], E['ISSUE9_JAR'], E['ISSUE9_JRI'] + '/JRI.jar']), 'Issue9Run', miner, 'params.txt', str(walltime)]
    with open(os.path.join(d, 'out.txt'), 'w') as f:
        child = subprocess.Popen(cmd, cwd=d, env=e, stdin=subprocess.DEVNULL, stdout=f, stderr=subprocess.STDOUT)
        try:
            status = child.wait(timeout=TIMEOUT)
        except subprocess.TimeoutExpired:
            child.kill()
            child.wait()
            status = 'no end in %d s' % TIMEOUT
    os.remove(os.path.join(d, 'scores.txt'))
    return Run(d, status, open(os.path.join(d, 'out.txt'), errors='replace').read())


def neighbours(b, genes, exps, p, data):
    """Every one-member change of a block that the limits and the rules for missing data allow, as (move, block). The rules are written down here from the
    description of the parameters: an added member may miss less than 0.3 of its values in the block, and a block less than 0.2 of all"""
    g, e = b
    free_g, free_e = p.get('FIX_GENES', 'false') == 'false', p.get('FIX_EXPS', 'false') == 'false'
    ret = []
    if free_g and len(g) > p['IMIN']:
        ret += [('g-', (tuple(x for x in g if x != y), e)) for y in g]
    if free_g and len(g) < p['IMAX']:
        ret += [('g+', (tuple(sorted(g + (y,))), e)) for y in range(1, genes + 1) if y not in g and lost(data, [y], e) < 0.3]
    if free_e and len(e) > p['JMIN']:
        ret += [('e-', (g, tuple(x for x in e if x != y))) for y in e]
    if free_e and len(e) < p['JMAX']:
        ret += [('e+', (g, tuple(sorted(e + (y,))))) for y in range(1, exps + 1) if y not in e and lost(data, g, [y]) < 0.3]
    return [(m, n) for m, n in ret if lost(data, *n) < 0.2]


def lost(data, g, e):
    cells = [data[i - 1][j - 1] is None for i in g for j in e]
    return sum(cells) / len(cells)
