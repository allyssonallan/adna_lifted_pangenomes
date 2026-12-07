"""Track F (paralogue screen of reference-private calls): shared paths and helpers. All inputs are read-only."""
import os, subprocess

F = '/home/test1/adna_clinical/revision_tracks/F'
WORK = f'{F}/work'
L2 = '/home/test1/adna_clinical/leviosam2_experiments'
# workspace of the variants track (call sets and calling BAMs of the six GRC arms; region pack). Read-only.
VWS = '/home/test1/adna_clinical/revision_tracks/_inputs/ws/133e26f5-3897-4f0d-ac1e-f6a90fe5fed1'
PACK = f'{VWS}/packdir/pack'
ENV = '/home/test1/.claude-science/conda/envs/leviosam/bin'
os.environ['PATH'] = ENV + ':' + os.environ['PATH']
IO = '/home/test1/adna_clinical/revision_tracks/io_slot.sh'

LIBS = sorted(os.listdir(f'{L2}/full/bams'))
PRIMARY = [l for l in LIBS if not l.startswith('Brazil')]          # 23 Lindo exomes + Enoque65
assert len(PRIMARY) == 24

REFS = ['grch37', 'grch38', 'chm13', 'cn1']                       # grch37 = hs37d5
FA = {'grch37': f'{L2}/refs/hs37d5/hs37d5.fa',
      'grch38': f'{L2}/refs/grch38_noalt/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna',
      'chm13': f'{L2}/refs/chm13v2_maskedY_rCRS/chm13v2.0_maskedY_rCRS.fa',
      'cn1': f'{L2}/refs/cn1/CN1v1.0.1_maskedY_rCRS.fa'}
PACKB = {'grch37': 'hs37d5', 'grch38': 'grch38', 'chm13': 'chm13', 'cn1': 'cn1'}
# call sets: direct/native per reference and the four lifted arms
GT = {'grch37': f'{VWS}/vc/hs37d5_direct/hs37d5_direct.genotypes.filtered.tsv.gz',
      'grch38': f'{VWS}/vc/grch38_direct/grch38_direct.genotypes.filtered.tsv.gz',
      'chm13': f'{L2}/full/vc/chm13/chm13.genotypes.filtered.tsv.gz',
      'cn1': f'{L2}/full/vc/cn1/cn1.genotypes.filtered.tsv.gz',
      'chm13_to_grch37': f'{VWS}/vc/hs37d5_from_chm13/hs37d5_from_chm13.genotypes.filtered.tsv.gz',
      'chm13_to_grch38': f'{VWS}/vc/grch38_from_chm13/grch38_from_chm13.genotypes.filtered.tsv.gz',
      'cn1_to_grch37': f'{VWS}/vc/hs37d5_from_cn1/hs37d5_from_cn1.genotypes.filtered.tsv.gz',
      'cn1_to_grch38': f'{VWS}/vc/grch38_from_cn1/grch38_from_cn1.genotypes.filtered.tsv.gz'}
LIFTS = ['chm13_to_grch37', 'chm13_to_grch38', 'cn1_to_grch37', 'cn1_to_grch38']
LIFT_BUILD = {l: l.split('_to_')[1] for l in LIFTS}
# calling BAMs (MAPQ>=25, primary, deduplicated, 3-bp end clip) and full unfiltered BAMs (same read names)
CALLBAM = {'grch37': f'{VWS}/vc/hs37d5_direct/bams/{{lib}}.bam', 'grch38': f'{VWS}/vc/grch38_direct/bams/{{lib}}.bam',
           'chm13': f'{L2}/full/vc/chm13/bams/{{lib}}.bam', 'cn1': f'{L2}/full/vc/cn1/bams/{{lib}}.bam'}
FULLBAM = {'grch37': f'{L2}/full/bams/{{lib}}/{{lib}}.hs37d5.bam', 'grch38': f'{L2}/full/bams/{{lib}}/{{lib}}.grch38.bam',
           'chm13': f'{L2}/full/bams/{{lib}}/{{lib}}.chm13.bam', 'cn1': f'{L2}/full/bams/{{lib}}/{{lib}}.cn1.bam'}
# chains (source -> target), copied into work/chains (gunzipped where needed)
CHAINSRC = {('chm13', 'grch37'): f'{L2}/chains_full/chm13v2-hs37d5.chain',
            ('chm13', 'grch38'): f'{L2}/chains_full/chm13v2-grch38.chain',
            ('cn1', 'grch37'): f'{L2}/chains_full/cn1-hs37d5.selfbuilt.chain',
            ('cn1', 'grch38'): f'{L2}/chains_full/cn1-grch38.selfbuilt.chain',
            ('cn1', 'chm13'): '/home/test1/adna_clinical/revision_tracks/_inputs/ws/'
                              '3891b842-664c-4204-8501-b526bd957169/dryad_deposit/chains/cn1-chm13.selfbuilt.chain.gz',
            ('grch37', 'grch38'): '/home/test1/Desktop/GC_silvia_cohort_fastqs/muc19_roadmap/results/local_ancestry/'
                                  'hg19ToHg38.over.chain.gz'}
MAIN = set([str(i) for i in range(1, 23)] + ['X', 'Y'] + [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY'])


def sh(cmd):
    return subprocess.run(['bash', '-o', 'pipefail', '-c', cmd], capture_output=True, text=True, check=True).stdout


def key(df):
    return df.chrom.astype(str) + ':' + df.pos.astype(str) + ':' + df.ref + ':' + df.alt
