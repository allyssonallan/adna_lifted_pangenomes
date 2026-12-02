s = open('sim/08_call_single.py').read()
s = s.replace('fq = open(OUT + ".qual30.vcf", "w"); fp = open(OUT + ".projectqc.vcf", "w")\nfq.write("\\n".join(head) + "\\n"); fp.write("\\n".join(head) + "\\n")',
              'fq = open(OUT + ".qual30.vcf", "w"); fp = open(OUT + ".projectqc.vcf", "w"); fn = open(OUT + ".projectqc_nodepth.vcf", "w")\nfq.write("\\n".join(head) + "\\n"); fp.write("\\n".join(head) + "\\n"); fn.write("\\n".join(head) + "\\n")')
s = s.replace('nq = npass = 0; reasons = {}', 'nq = npass = nnd = 0; reasons = {}')
s = s.replace('    if not why: fp.write(rec); npass += 1\nfq.close(); fp.close()\nfor k in ("qual30", "projectqc"):',
              '    if not why: fp.write(rec); npass += 1\n    if not [w for w in why if w != "depth_outlier"]: fn.write(rec); nnd += 1\nfq.close(); fp.close(); fn.close()\nfor k in ("qual30", "projectqc", "projectqc_nodepth"):')
s = s.replace('f.write(f"median_dp_records_dp_ge3\\t{med}\\nn_biallelic_nonref\\t{len(lines)}\\nn_qual30\\t{nq}\\nn_projectqc\\t{npass}\\n")',
              'f.write(f"median_dp_records_dp_ge3\\t{med}\\nn_biallelic_nonref\\t{len(lines)}\\nn_qual30\\t{nq}\\nn_projectqc\\t{npass}\\nn_projectqc_nodepth\\t{nnd}\\n")')
s = s.replace('Outputs <out>.projectqc.vcf.gz (genotypes passing every filter) and <out>.qual30.vcf.gz (QUAL>=30 only).',
              'Outputs <out>.projectqc.vcf.gz (genotypes passing every filter), <out>.projectqc_nodepth.vcf.gz (every filter except\nthe depth-outlier rule, which rejects well-covered target sites of a deep exome because the median is taken over all\nrecords with DP>=3, mostly off-target) and <out>.qual30.vcf.gz (QUAL>=30 only).')
assert 'projectqc_nodepth.vcf' in s and 'nnd += 1' in s and 'n_projectqc_nodepth' in s
open('sim/08_call_single.py', 'w').write(s)
s = open('sim/11_s2_variants.py').read()
assert 'for cs in ("projectqc", "qual30"):' in s
s = s.replace('for cs in ("projectqc", "qual30"):', 'for cs in ("projectqc", "projectqc_nodepth", "qual30"):')
open('sim/11_s2_variants.py', 'w').write(s)
s = open('sim/12_aggregate_variants.py').read()
s = s.replace('(projectqc|qual30)', '(projectqc_nodepth|projectqc|qual30)')
s = s.replace('n_calls_projectqc=int(cs.get("n_projectqc", 0)))', 'n_calls_projectqc=int(cs.get("n_projectqc", 0)))  # n_projectqc_nodepth is in callstats.tsv')
open('sim/12_aggregate_variants.py', 'w').write(s)
import ast
for f in ('sim/08_call_single.py', 'sim/11_s2_variants.py', 'sim/12_aggregate_variants.py'): ast.parse(open(f).read())
print('patched')
