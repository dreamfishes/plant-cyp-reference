"""Read the saved result pages results/p450atlas_check/raw/*.html into results.tsv, following rules.md, and print the counts. No network."""
import csv, re
from collections import Counter
from pathlib import Path

D = Path('results/p450atlas_check')
rows = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
strip = lambda s: re.sub(r'<[^>]+>', '', s).strip()


def parse(page):
    field = lambda k: (re.search(re.escape(k) + r'</td>\s*<td[^>]*>(.*?)</td>', page, re.S) or [None, ''])[1]
    concl = re.search(r"class='conclusion'>(.*?)</div>", page, re.S)
    concl = strip(concl[1]) if concl else ''
    sub = re.search(r'belongs to the CYP(\d+)([A-Z]*) ', concl)
    ver = re.search(r'P450 atlas ver\.\s*([\d.]+\d)', page)
    body = re.search(r'<tbody>(.*?)</tbody>', page, re.S)
    hits = []
    for tr in re.split(r"<tr'?>", body[1])[1:] if body else []:
        td = [strip(x) for x in re.findall(r'<td>(.*?)</td>', tr, re.S)]
        hits.append(dict(zip(('name', 'pid', 'alen', 'slen', 'taxon'), td)))
    ev = re.search(r'e-value = ([^<\s]+)', page)
    return dict(qname=strip(field('Query name:')), site_status=strip(field('Status:')), version=ver[1] if ver else '',
                best=strip(field('Best match:')), best_pid=strip(field('Best seqId:')).rstrip('%'),
                seq=re.sub(r'\s', '', strip(field('Query sequence:'))), conclusion=concl,
                family='CYP' + sub[1] if sub else '', subfamily='CYP' + sub[1] + sub[2] if sub else '',
                evalue=ev[1] if ev else '', hits=hits)


def same(site, other):
    return 'no_result' if not site else 'agree' if site == other else 'differ'


def main():
    q = rows(D / 'queries.tsv')
    seqs = dict(r.split('\n')[:2] for r in Path('work/p450atlas_check/queries.fa').read_text().split('>')[1:])
    jobs = {j['qid']: j for j in rows(D / 'jobs.tsv')}
    out = []
    for x in q:
        f = D / 'raw' / f"{x['qid']}.html"
        r = parse(f.read_text()) if f.exists() else parse('')
        if f.exists():
            assert r['qname'] == x['qid'] and r['seq'] == seqs[x['qid']], x['qid']
        full = [h for h in r['hits'] if float(h['pid']) == 100]
        # the column alignment length of the site is the number of identical residues; seqId is divided by the shorter length
        for h in r['hits']:
            assert abs(100 * int(h['alen']) / min(int(x['length']), int(h['slen'])) - float(h['pid'])) < .02, (x['qid'], h)
        whole = [h for h in full if h['alen'] == x['length']]
        own = [float(h['pid']) for h in r['hits'] if 'CYP' + h['name'] == re.sub('[ab]$', '', x['current_name'])]
        j = jobs.get(x['qid'], {})
        out.append({**{k: x[k] for k in ('qid', 'id', 'reason', 'current_name', 'current_family', 'current_subfamily', 'm2_family', 'm2_identity')},
                    'submitted_utc': j.get('submitted_utc', ''), 'job_url': j.get('job_url', ''), 'job_status': j.get('status', 'not_submitted'),
                    'atlas_version': r['version'], 'atlas_family': r['family'], 'atlas_subfamily': r['subfamily'],
                    'atlas_best': r['best'], 'atlas_best_pid': r['best_pid'], 'atlas_evalue': r['evalue'], 'atlas_conclusion': r['conclusion'],
                    'family_vs_current': same(r['family'], x['current_family']), 'subfamily_vs_current': same(r['subfamily'], x['current_subfamily']),
                    'family_vs_m2': same(r['family'], x['m2_family']),
                    'hit100': int(bool(full)) if r['hits'] else 'NA', 'hit100_whole_query': int(bool(whole)) if r['hits'] else 'NA',
                    'hit100_names': ';'.join(h['name'] for h in full), 'same_name_best_pid': max(own) if own else '',
                    'n_hits': len(r['hits']),
                    'top5': '; '.join(f"{h['name']} {h['pid']}% {h['alen']}/{h['slen']} {h['taxon']}" for h in r['hits'][:5])})
    with open(D / 'results.tsv', 'w') as o:
        w = csv.DictWriter(o, out[0], delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(out)
    for k in ('job_status', 'atlas_version', 'family_vs_current', 'subfamily_vs_current', 'family_vs_m2', 'hit100', 'hit100_whole_query'):
        for g in ('known_error', 'low_identity'):
            print(k, g, dict(Counter(str(r[k]) for r in out if r['reason'] == g)), sep='\t')
    print('same-name hit', sum(r['same_name_best_pid'] != '' for r in out), 'n', len(out))
    print('current/m2/atlas', dict(Counter((r['current_family'], r['m2_family'], r['atlas_family']) for r in out if r['reason'] == 'known_error')))


if __name__ == '__main__':
    main()
