import json, re, sys, os, html
N = json.load(open('numbers/N_all.json')); META = json.load(open('numbers/crossref_meta.json'))
FILL = json.load(open('ms/fill.json')) if os.path.exists('ms/fill.json') else {}
# Supplementary Table index and count from the workbook index written by derive/ (kept in step with the sheets)
if os.path.exists('wb/_index.tsv'):
    import csv
    _rows = list(csv.DictReader(open('wb/_index.tsv'), delimiter='\t'))
    FILL['TABLE_INDEX'] = '| Supplementary Table | Sheet | Content |\n|---|---|---|\n' + '\n'.join(
        f"| {int(r['sheet'][1:3])} | {r['sheet']} | {r['description']} |" for r in _rows)
    FILL['NTAB'] = str(len(_rows))

def fmt_author(a):
    fam = a.get('family') or a.get('name') or ''
    giv = a.get('given') or ''
    ini = ' '.join(p[0] + '.' for p in re.split(r'[\s\-\.]+', giv) if p)
    return (fam + ', ' + ini).strip().rstrip(',')

def fmt_ref(m):
    au = m.get('author') or []
    if len(au) > 5: auth = fmt_author(au[0]) + ' et al.'
    elif len(au) > 1: auth = ', '.join(fmt_author(a) for a in au[:-1]) + ' & ' + fmt_author(au[-1])
    elif au: auth = fmt_author(au[0])
    else: auth = ''
    title = re.sub(r'<[^>]+>', '', html.unescape((m.get('title') or [''])[0])).strip().rstrip('.')
    title = re.sub(r'\s+', ' ', title)
    j = (m.get('short-container-title') or m.get('container-title') or [''])
    j = html.unescape(j[0]) if j else ''
    yr = None
    for k in ('published-print', 'published-online', 'published', 'issued', 'posted', 'created'):
        if m.get(k) and m[k].get('date-parts') and m[k]['date-parts'][0] and m[k]['date-parts'][0][0]:
            yr = m[k]['date-parts'][0][0]; break
    vol = m.get('volume'); pg = m.get('page') or m.get('article-number')
    doi = m.get('DOI')
    if m.get('type') == 'posted-content':
        inst = m.get('institution', [{}])[0].get('name') if m.get('institution') else 'bioRxiv'
        s = f"{auth} {title}. Preprint at *{inst or 'bioRxiv'}* https://doi.org/{doi} ({yr})."
    else:
        s = f"{auth} {title}. *{j}*"
        if vol: s += f" **{vol}**"
        if pg: s += f", {pg.replace('-', '–')}"
        s += f" ({yr})."
        if not pg and doi: s = s[:-1] + f". https://doi.org/{doi}"
    return s

def compress(nums):
    nums = sorted(set(nums)); out = []; i = 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j+1] == nums[j] + 1: j += 1
        out.append(str(nums[i]) if j == i else (f"{nums[i]},{nums[j]}" if j == i + 1 else f"{nums[i]}–{nums[j]}"))
        i = j + 1
    return ','.join(out)

def build(src, dst, with_refs=True):
    t = open(src).read()
    for _ in range(2):
        for k, v in FILL.items(): t = t.replace('%%' + k + '%%', v)
    left = sorted(set(re.findall(r'%%\w+%%', t)))
    miss = sorted(set(k for k in re.findall(r'«([^»]+)»', t) if k not in N))
    assert not miss, miss
    t = re.sub(r'«([^»]+)»', lambda m: str(N[m.group(1)]), t)
    t = re.sub(r'(\d(?:\.\d+)?)e-0?(\d+)', lambda m: f"{m.group(1)} × 10^−{m.group(2)}^", t)
    order = []
    def cite(m):
        ks = [k.strip().lstrip('@') for k in re.split(r';', m.group(1))]
        for k in ks:
            assert k in META, k
            if k not in order: order.append(k)
        return '^' + compress([order.index(k) + 1 for k in ks]) + '^'
    t = re.sub(r'\s*\[@([^\]]+)\]', cite, t)
    if with_refs and order:
        refs = '\n'.join(f"{i+1}. {fmt_ref(META[k])}" for i, k in enumerate(order))
        t = t.replace('%REFERENCES%', refs)
    import glob
    def addfig(m):
        g = sorted(glob.glob(f"fig/SuppFig{m.group(1)}_*.png"))
        return (f"![]({g[0]})\n\n" if g else '') + m.group(0)
    t = re.sub(r'\*\*Supplementary Fig\. (\d+) \|', addfig, t)
    open(dst, 'w').write(t)
    return left, order

if __name__ == '__main__':
    for src, dst in (('ms/main_template.md', 'ms/Manuscript.md'), ('ms/si_template.md', 'ms/Supplementary_Information.md')):
        left, order = build(src, dst)
        print(dst, 'unfilled markers:', left, '| references:', len(order))
