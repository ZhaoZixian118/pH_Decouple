#!/usr/bin/env python3
"""within-mutation correlation without P00644: permutation p and cluster CI."""
import csv, json
from collections import defaultdict
from pathlib import Path
import numpy as np
TOPIC=Path(__file__).resolve().parent.parent; RES=TOPIC/'results'
RNG=np.random.default_rng(27); BASES=('thermompnn','esm_if1','esm2'); NPERM=2000; NBOOT=500

rows=list(csv.DictReader(open(RES/'cv_predictions.tsv',encoding='utf-8'),delimiter='\t'))
obs={}
for b in BASES:
    obs[b]={(r['uniprot'],r['substitution']) for r in rows if r['base']==b and int(r['ionizable'])==1 and (float(r['ph'])<5.5 or float(r['ph'])>7.5)}
common=set.intersection(*obs.values())

def groups_for(b):
    # group record: (uniprot, ph, y, ridge, ionizable)
    G=defaultdict(list)
    for r in rows:
        if r['base']!=b: continue
        if (r['uniprot'],r['substitution']) not in common or r['uniprot']=='P00644': continue
        G[(r['uniprot'],r['substitution'],r['method'])].append(
            (r['uniprot'],float(r['ph']),float(r['y']),float(r['ridge']),int(r['ionizable'])))
    return [v for v in G.values() if len(v)>=2 and any(x[4] and (x[1]<5.5 or x[1]>7.5) for x in v)]

def stat(G, perm):
    Y,P=[],[]
    for v in G:
        ys=np.array([x[2] for x in v]); ps=np.array([x[3] for x in v])
        p=ps[RNG.permutation(len(ps))] if perm else ps
        sel=[i for i,x in enumerate(v) if x[4] and (x[1]<5.5 or x[1]>7.5)]
        Y.extend(ys[sel]-ys.mean()); P.extend(p[sel]-p.mean())
    return float(np.corrcoef(Y,P)[0,1])

def cluster_corr(G):
    """Protein-cluster bootstrap that honours draw multiplicity."""
    by_prot=defaultdict(list)
    for v in G:
        by_prot[v[0][0]].append(v)
    prots=sorted(by_prot)
    boots=[]
    for _ in range(NBOOT):
        Y,P=[],[]
        for prot in RNG.choice(prots,size=len(prots),replace=True):
            for v in by_prot[prot]:
                ys=np.array([x[2] for x in v]); ps=np.array([x[3] for x in v])
                sel=[i for i,x in enumerate(v) if x[4] and (x[1]<5.5 or x[1]>7.5)]
                Y.extend(ys[sel]-ys.mean()); P.extend(ps[sel]-ps.mean())
        boots.append(np.corrcoef(Y,P)[0,1] if len(Y)>10 else np.nan)
    boots=np.array([x for x in boots if np.isfinite(x)])
    return [float(np.percentile(boots,2.5)), float(np.percentile(boots,97.5))]

out={}
for b in BASES:
    G=groups_for(b)
    assert all(isinstance(v[0][0],str) and len(v[0][0])>=4 for v in G), "cluster key must be UniProt"
    r=stat(G,False)
    null=np.array([stat(G,True) for _ in range(NPERM)])
    out[b]={'observed_r':r,
            'perm_p_one_sided':float((1+np.sum(null>=r))/(1+len(null))),
            'null_mean':float(null.mean()),'ci_protein':cluster_corr(G)}
print(json.dumps(out,indent=2))
(RES/'lopo_within.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
