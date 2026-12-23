"""Score development calls or an isolated fold. Comparisons use the same IDs in both arms."""
import math
import random
import sys
from collections import Counter, defaultdict
from itertools import combinations, groupby
from statistics import mean, median

from pathlib import Path

from common import batch, FIELDS, OUT, SEED, SPECIES, W, fold, metadata, rows, table

REMOTE = W/'m4.download/work/run/m4'
TIMING = W/'tree.download/work/run/timing'
TAGS = ('full','start','mid','end')
METHODS = ('M1','M2','M2_40','M3','M4')
CODES = 'ok empty_ref no_hit no_second below40 outside_tree low_lwr no_placement tool_error'.split()


def ratio(a: int,b: int) -> float | str:
    return a/b if b else 'NA'


def verdict(lo: float,hi: float) -> str:
    if lo>=-0.01 and hi<=0.01:
        return 'equivalent'
    if lo>0:
        return 'better'
    if hi<0:
        return 'worse'
    return 'inconclusive'


def interval(values: list[float]) -> tuple:
    rng = random.Random(SEED)
    n = len(values)
    dist = sorted(math.fsum(rng.choices(values,k=n))/n for _ in range(10000))
    lo,hi = dist[249],dist[9749]
    return lo,hi,verdict(lo,hi)


def bootstrap(data: dict) -> dict:
    # Each fold contributes one paired accuracy difference. Reuse the same draws for sensitivity.
    means = {f:sum(ds)/len(ds) for f,ds in data.items() if ds}
    if not means:
        return dict(folds=0,verdict='NA')
    lo,hi,v = interval(list(means.values()))
    fragile = []
    for f,mu in means.items():
        ds = data[f]
        if len(ds)>1:
            for delta in sorted(set(ds)):
                alt = dict(means)
                alt[f] = (sum(ds)-delta)/(len(ds)-1)
                if interval(list(alt.values()))[2]!=v:
                    fragile.append(f'{f}/{delta}')
    return dict(folds=len(means),delta=mean(means.values()),lo=lo,hi=hi,verdict=v,
                deletion_changes=','.join(fragile))


def four(a: dict,b: dict) -> dict:
    if a.keys()!=b.keys():
        raise ValueError('Unpaired IDs')
    counts = Counter((a[i],b[i]) for i in a)
    return dict(n=len(a),both=counts[1,1],a_only=counts[1,0],b_only=counts[0,1],
                neither=counts[0,0],a_errors=len(a)-sum(a.values()),b_errors=len(b)-sum(b.values()),
                one_net=int(abs(counts[1,0]-counts[0,1])==1))


def risk(data: list) -> list:
    curves = []
    for tag in TAGS:
        base = [x for x in data if x['method']=='M2' and x['input']==tag]
        for scope in ('all','known'):
            pool = [x for x in base if scope=='all' or x['known']]
            for score in ('identity','gap'):
                usable = [x for x in pool if x[score]!='' and x['code']=='ok']
                usable.sort(key=lambda x:-float(x[score]))
                n = errors = 0
                for threshold,group in groupby(usable,key=lambda x:float(x[score])):
                    for x in group:
                        n += 1
                        errors += 1-x['right']
                    curves.append(dict(input=tag,scope=scope,score=score,threshold=threshold,
                                      total=len(pool),accepted=n,errors=errors,coverage=n/len(pool),
                                      risk=errors/n,errors_per_query=errors/len(pool)))
    return curves


def plot(curves: list) -> None:
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 575" font-family="sans-serif" font-size="13">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<text x="42" y="25" font-size="17">M2 · development only · family error among accepted queries</text>',
           '<text x="675" y="25" fill="#006e80">● Identity</text><text x="783" y="25" fill="#b44b17">● Relative gap</text>']
    for j,scope in enumerate(('all','known')):
        for k,tag in enumerate(TAGS):
            x,y = 48+226*k,85+243*j
            svg.append(f'<text x="{x}" y="{y-16}">{tag} · {scope}</text>')
            for t in (0,0.25,0.5,0.75,1):
                h = y+170*(1-t)
                svg.append(f'<path d="M{x} {h}h185" stroke="#dae0e5"/>')
                if not k:
                    svg.append(f'<text x="4" y="{h+4}">{t:.0%}</text>')
            for t in (0,0.5,1):
                svg.append(f'<text x="{x+t*185}" y="{y+190}" text-anchor="middle">{t:.0%}</text>')
            for metric,color in [('identity','#006e80'),('gap','#b44b17')]:
                pts = ' '.join(f"{x+r['coverage']*185:.2f},{y+(1-r['risk'])*170:.2f}" for r in curves
                               if (r['scope'],r['input'],r['score'])==(scope,tag,metric))
                svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="1.6" points="{pts}"/>')
    svg.append('<text x="470" y="557" text-anchor="middle">Fraction automatically accepted</text></svg>')
    (OUT/'risk.svg').write_text('\n'.join(svg))


def atlas(data: list) -> None:
    base = sorted((x for x in data if x['method']=='M2' and x['input']=='full'),key=lambda x:x['query'])
    wrong = [x for x in base if x['known'] and not x['right']]
    rng = random.Random(SEED)
    chosen = rng.sample(wrong,50) if len(wrong)>50 else wrong.copy()
    low = sorted((x for x in base if x['identity']!=''),key=lambda x:float(x['identity']))[:math.ceil(len(base)/10)]
    chosen.extend(rng.sample([x for x in low if x not in wrong],50-len(chosen)))
    table(OUT/'atlas50.tsv','id fold reason true_family called identity',
          (dict(id=x['query'],fold=x['fold'],reason='known_error' if x in wrong else 'low_identity',
                true_family=x['truth'],called=x['family'],identity=x['identity']) for x in chosen))


def absent(data: list) -> None:
    groups = defaultdict(list)
    for x in data:
        if not x['known']:
            # Do not pool fallback BLAST scores with LWR.
            groups[x['input'],x['fold'],x['method'],x['mode'],x['family'],x['code']].append(x)
    result = []
    for (tag,name,method,mode,family,code),group in sorted(groups.items()):
        scores = [float(x['score']) for x in group if x['score']!='']
        result.append(dict(input=tag,fold=name,method=method,mode=mode,family=family,code=code,
                           n=len(group),same=sum(x['same_clan']==1 for x in group),
                           no_clan=sum(x['same_clan']=='' for x in group),scored=len(scores),
                           minimum=min(scores,default=''),median=median(scores) if scores else '',
                           maximum=max(scores,default='')))
    table(OUT/'absent_summary.tsv','input fold method mode family code n same no_clan scored minimum median maximum',result)


def coverage_control(full: dict, draws: list[dict]) -> tuple[list,dict]:
    """Paired M2 correctness by fold and query. Average 20 draws before resampling folds."""
    if len(draws)!=20 or any(rep.keys()!=full.keys() for rep in draws):
        raise ValueError('Require 20 matched coverage draws')
    diff = {}
    paired = []
    for f,b in full.items():
        for j,rep in enumerate(draws,1):
            paired.append(dict(fold=f,draw=j,**four(rep[f],b)))
        diff[f] = [b[i]-mean(rep[f][i] for rep in draws) for i in b]
    return paired,bootstrap(diff)


def correct(x: dict, f: str, c: str) -> tuple[int,int]:
    accepted = x['code'] in ('ok','outside_tree')
    return (int(accepted and x['family']==f),
            int((accepted or x['code'] in ('below40','low_lwr')) and x['clan']==c))


def tree_pairs(data: list) -> None:
    blast = {(x['fold'],x['query']):x for x in data if x['method']=='M2'}
    paired = []
    for x in data:
        if x['method']!='M4' or x['mode']!='tree':
            continue
        b = blast[x['fold'],x['query']]
        paired.append(dict(fold=x['fold'],input=x['input'],query=x['query'],truth=x['truth'],known=x['known'],
                           m2_family=b['family'],m2_right=b['right'],m4_family=x['family'],
                           m4_code=x['code'],m4_right=x['right']))
    table(OUT/'tree_pairs.tsv','fold input query truth known m2_family m2_right m4_family m4_code m4_right',paired)


def nested_errors(data: list) -> None:
    pairs = {frozenset((p['family'],p['other'])):p for p in rows(Path('methods/benchmark/nested.tsv'))}
    result = []
    for x in data:
        if x['known'] and not x['right'] and x['input']=='full':
            p = pairs.get(frozenset((x['truth'],x['family'])),{})
            result.append(dict(fold=x['fold'],method=x['method'],query=x['query'],truth=x['truth'],
                               called=x['family'],code=x['code'],**p))
    table(OUT/'nested_errors.tsv','fold method query truth called code family other relation',result)


def domain_status(path: Path, parents: set) -> dict:
    records = rows(path)
    status = {x['id']:x['status'] for x in records}
    if len(records)!=len(status) or status.keys()!=parents or set(status.values())-{'ok','no_domain','short','skip'}:
        raise ValueError(f'Invalid domain manifest: {path}')
    return status


def fragment_counts(name: str, q: list, status: dict) -> dict:
    counts = Counter(status[i] for i in q)
    return dict(fold=name,n=len(q),ok=counts['ok'],no_domain=counts['no_domain'],
                short=counts['short'],skip=counts['skip'])


def collect(methods: tuple, m: dict, folds: dict, single: bool) -> list:
    domains = domain_status(W/'routes/domains.tsv',{i for q,_ in folds.values() for i in q})
    data,usage = [],[]
    for name,(q,r) in folds.items():
        fams = {m[i]['family'] for i in r}
        ath = {m[i]['family'] for i in r if SPECIES.get(m[i]['taxid'])=='Ath'}
        d = W/'mac'/name
        paths = {'M1':d/'M1/calls.tsv', 'M2':W/'routes'/f'{name}.M2.tsv', 'M2_40':d/'M2/threshold.tsv',
                 'M3':d/'M3/calls.tsv', 'M4':REMOTE/name/'calls.tsv'}
        for method in methods:
            p = paths[method]
            base = REMOTE/name if method=='M4' else d/method.split('_')[0]
            usage.extend(rows(base/('threshold_usage.tsv' if method=='M2_40' else 'usage.tsv')))
            expected = set(q)
            if method!='M1':
                expected.update(i+'__'+tag for i in q if domains[i]=='ok' for tag in TAGS[1:])
            calls = rows(p)
            if len(calls)!=len(expected) or {x['query'] for x in calls}!=expected:
                raise ValueError(p)
            for x in calls:
                i,_,tag = x['query'].partition('__')
                f,c = m[i]['family'],m[i]['clan']
                if x['code'] not in CODES:
                    raise ValueError(x)
                right,clan_right = correct(x,f,c)
                x.update(fold=name,method=method,input=tag or 'full',parent=i,truth=f,true_clan=c,
                         known=int(f in fams),own_known=int(f in (ath if method=='M1' else fams)),
                         right=right,clan_right=clan_right,
                         same_clan=int(x['clan']==c) if x['clan'] else '',
                         fallback_right=int(x['code'] in ('ok','outside_tree') and x['family']==f))
                data.append(x)
    table(OUT/'fragment_status.tsv','fold n ok no_domain short skip',
          (fragment_counts(name,q,domains) for name,(q,_) in folds.items()))
    table(OUT/'usage.tsv','fold method seconds peak_MiB',usage)
    if single or 'M4' not in methods:
        return data
    if (TIMING/'mode').read_text()!=(W/'routes/mode').read_text():
        raise ValueError('Calibration and placement modes differ')
    table(OUT/'timing.tsv','mode n align_trim_s tree_s target estimate_s allowed peak_MiB',
          (dict(rows(TIMING/mode/'timing.tsv')[0],peak_MiB=rows(TIMING/mode/'usage.tsv')[0]['peak_MiB'])
           for mode in ('fast','slow')))
    return data


def main() -> None:
    global OUT
    if sys.argv[1:] not in ([],['--mac-only'],['--batch']):
        raise SystemExit('score.py [--mac-only | --batch]')
    single = sys.argv[1:]==['--batch']
    active = METHODS[:-1] if sys.argv[1:]==['--mac-only'] else METHODS
    if single:
        name,m,q,r,_ = batch()
        folds = {name:(q,r)}
        OUT = Path('results')
    else:
        m = metadata()
        folds = {name:fold(name,m) for name in SPECIES.values()}
    data = collect(active,m,folds,single)
    if 'M4' in active:
        tree_pairs(data)
    if not single:
        nested_errors(data)
        atlas(data)
    fields = 'fold input method parent truth true_clan known own_known right clan_right same_clan fallback_right '+FIELDS
    table(OUT/'calls.tsv',fields,data)
    table(OUT/'absent.tsv',fields,(x for x in data if not x['known']))
    absent(data)
    curves = risk(data)
    table(OUT/'risk.tsv','input scope score threshold total accepted errors coverage risk errors_per_query',curves)
    if not single:
        plot(curves)
    groups = defaultdict(list)
    for x in data:
        groups[x['input'],x['fold'],x['method']].append(x)
    accuracy,failures,pairs,frags,summary,boot = [],[],[],[],[],[]
    differences = defaultdict(dict)
    for tag in TAGS:
        methods = active if tag=='full' else active[1:]
        if not any(key[0]==tag for key in groups):
            continue
        for name in folds:
            values = {}
            for method in methods:
                g = groups[tag,name,method]
                k = [x for x in g if x['known']]
                own = [x for x in g if x['own_known']]
                key = dict(input=tag,fold=name,method=method)
                n = len(g)
                hits = sum(x['right'] for x in g)
                clan = sum(x['clan_right'] for x in g)
                accuracy.append(dict(**key,n=n,K=len(k),U=n-len(k),coverage=ratio(len(k),n),
                               clan_hits=clan,clan_acc=ratio(clan,n),hits=hits,end_acc=ratio(hits,n),
                               known_acc=ratio(hits,len(k)),known_errors=len(k)-hits,
                               own_K=len(own),own_acc=ratio(hits,len(own)),fallback_hits=sum(x['fallback_right'] for x in g),
                               fallback_clan_hits=sum(x['clan_right'] or int(x['code']=='outside_tree' and x['same_clan']==1) for x in g)))
                codes = Counter(x['code'] for x in g)
                failures.append(dict(**key,**{code:codes[code] for code in CODES},ties=sum(x['tie']=='1' for x in g)))
                values[method] = {metric:{x['parent']:x[field] for x in subset}
                                  for metric,subset,field in [('clan',g,'clan_right'),('known',k,'right'),
                                                              ('end',g,'right'),('known_fallback',k,'fallback_right')]}
                if tag!='full':
                    full = {x['parent']:x['right'] for x in groups['full',name,method]}
                    for scope in ('known','end'):
                        b = values[method][scope]
                        frags.append(dict(**key,scope=scope,**four({i:full[i] for i in b},b)))
            for a,b in combinations(methods,2):
                for metric in values[a]:
                    if metric=='known_fallback' and (a,b)!=('M2','M4'):
                        continue
                    left,right = values[a][metric],values[b][metric]
                    pairs.append(dict(input=tag,fold=name,metric=metric,a=a,b=b,**four(left,right)))
                    differences[tag,metric,a,b][name] = [right[i]-left[i] for i in left]
        for method in methods:
            current = [x for x in accuracy if x['input']==tag and x['method']==method]
            for metric,hits,denom in [('clan','clan_hits','n'),('known','hits','K'),('end','hits','n'),
                                      ('coverage','K','n'),('known_fallback','fallback_hits','K'),
                                      ('end_fallback','fallback_hits','n'),('clan_fallback','fallback_clan_hits','n')]:
                vals = [x[hits]/x[denom] for x in current if x[denom]]
                total = sum(x[denom] for x in current)
                successes = sum(x[hits] for x in current)
                macro = mean(vals) if vals else 'NA'
                summary.append(dict(input=tag,method=method,metric=metric,hits=successes,n=total,
                                    micro=ratio(successes,total),macro=macro,species_equal='NA' if single else macro,folds=len(vals)))
    for (tag,metric,a,b),ds in ([] if single else differences.items()):
        boot.append(dict(input=tag,metric=metric,a=a,b=b,**bootstrap(ds)))
    totals = []
    for method in active:
        for portion in ('full','fragments'):
            subset = [x for x in failures if x['method']==method and (x['input']=='full')==(portion=='full')]
            if subset:
                totals.append(dict(method=method,input=portion,**{k:sum(x[k] for x in subset) for k in CODES+['ties']}))
    for filename,result in [('failure_totals',totals),('accuracy',accuracy),('failures',failures),('pairs',pairs),('fragments',frags),
                            ('summary',summary),('bootstrap',boot)]:
        if not result:
            continue
        table(OUT/(filename+'.tsv'),' '.join(result[0]),result)


if __name__=='__main__':
    main()
