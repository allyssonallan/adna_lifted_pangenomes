"""Shared constants for the coverage track."""
import os
R = __import__("os").environ.get("LEVIOSAM2_ADNA_ROOT", ".")
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PACK = f'{W}/pack'
RES = f'{W}/scratch/res'
REFS = {'hs37d5': f'{R}/refs/hs37d5/hs37d5.fa',
        'grch38': f'{R}/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna',
        'chm13': f'{R}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa',
        'cn1': f'{R}/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa'}
BUILDS = ['hs37d5', 'grch38', 'chm13', 'cn1']
# arm -> (bam suffix, coordinate build, kind, source reference)
ARMS = {'hs37d5': ('hs37d5.bam', 'hs37d5', 'direct', 'hs37d5'),
        'grch38': ('grch38.bam', 'grch38', 'direct', 'grch38'),
        'chm13': ('chm13.bam', 'chm13', 'direct', 'chm13'),
        'cn1': ('cn1.bam', 'cn1', 'direct', 'cn1'),
        'chm13_to_hs37d5': ('chm13_to_hs37d5-final.bam', 'hs37d5', 'lifted', 'chm13'),
        'cn1_to_hs37d5': ('cn1_to_hs37d5-final.bam', 'hs37d5', 'lifted', 'cn1'),
        'chm13_to_grch38': ('chm13_to_grch38-final.bam', 'grch38', 'lifted', 'chm13'),
        'cn1_to_grch38': ('cn1_to_grch38-final.bam', 'grch38', 'lifted', 'cn1')}
CLASSES = ['autosomes', 'chrX', 'chrY', 'chrM', 'other_contigs']
DMAX = int(os.environ.get('COV_DMAX', 512))   # depth histogram bins 0..DMAX-1 (last bin = >=DMAX-1; exact sums kept separately);
                                               # 512 per library (max depth is checked), 8192 for the pooled depth
def contig_class(c):
    n = c[3:] if c.startswith('chr') else c
    if n.isdigit() and 1 <= int(n) <= 22: return 0
    if n == 'X': return 1
    if n == 'Y': return 2
    if n in ('M', 'MT'): return 3
    return 4
def libraries():
    """All 26 libraries of full/samples.tsv (COV_LIBS=a,b,c restricts the list: code tests only)."""
    l = [l.split('\t')[0] for l in open(f'{R}/full/samples.tsv').read().strip().split('\n')[1:]]
    if os.environ.get('COV_LIBS'): l = [x for x in l if x in os.environ['COV_LIBS'].split(',')]
    return l
TEST = bool(os.environ.get('COV_LIBS'))
def lib_group(l):
    if l.startswith('Brazil'): return 'sensitivity_Brazil'
    return 'shotgun_Enoque65' if l == 'Enoque65' else 'exome_Lindo'
