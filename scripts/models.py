"""Fit once per distinct eligible set. No old model files or tables are inputs."""
from pathlib import Path
import sys, time, json, hashlib, resource, platform
import pandas as pd
import numpy as np
import pydeseq2
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

D=Path(__file__).resolve().parents[1]/'rebuild'
T=D/'fits'

def design(route):
    retina=route=='retina';dataset='retina' if retina else 'choroid'
    labels=['Healthy','wAMD'] if retina else ['control','nAMD']
    s=pd.read_csv(D/f'{dataset}_support.tsv',sep='\t')
    counts=pd.read_csv(D/f'{dataset}_counts.tsv.gz',sep='\t',index_col=0,keep_default_na=False).T
    if not counts.columns.is_unique or not counts.index.is_unique:raise ValueError('feature or sample collision')
    if not retina:s=s[s.route==route]
    s=s[s.condition.isin(labels)].sort_values(['condition','donor']).copy()
    if not s.donor.is_unique:raise ValueError('duplicated donor')
    threshold_list=[20,5,10,19,23,24,30,50,100] if retina else [20,10,19,30,50]
    seen={};plans=[];tasks=[]
    for threshold in threshold_list:
        g=s[s['n7' if retina else 'cells']>=threshold].copy();ids=g['donor' if retina else 'unit'].tolist();key=tuple(ids)
        if threshold==20 and set(ids)!=set(s[s.eligible]['donor' if retina else 'unit']):raise ValueError('primary selection')
        nref,ncase=(sum(g.condition==c) for c in labels);fit='not_fitted_insufficient_donors'
        if min(nref,ncase)>=2:
            if key not in seen:
                seen[key]=f'{route}_min{threshold}';tasks.append((seen[key],counts.loc[ids],pd.DataFrame({'group':pd.Categorical(g.condition.tolist(),categories=labels)},index=ids),labels))
            fit=seen[key]
        plans.append([route,threshold,nref,ncase,','.join(g.donor),fit])
    return pd.DataFrame(plans,columns=['route','threshold','n_ref','n_case','donors','fit']),tasks

def fit(name,counts,meta,labels):
    start=time.monotonic();keep=(counts.sum(axis=0)>=10)&((counts>0).sum(axis=0)>=2);filtered=counts.loc[:,keep]
    dds=DeseqDataSet(counts=filtered,metadata=meta,design='~ group',fit_type='mean',size_factors_fit_type='poscounts',min_replicates=2,refit_cooks=False,quiet=True,n_cpus=1)
    dds.deseq2();result=DeseqStats(dds,contrast=['group',labels[1],labels[0]],alpha=.05,cooks_filter=True,independent_filter=True,quiet=True,n_cpus=1);result.summary();r=result.results_df
    if not r.index.equals(filtered.columns):raise ValueError('feature order changed')
    out=T/(name+'.tsv.gz');r.to_csv(out,index_label='feature',sep='\t',mode='x',compression={'method':'gzip','mtime':0})
    rec=dict(name=name,case=labels[1],ref=labels[0],design='~ group',ids=meta.index.tolist(),groups=meta.group.tolist(),input_features=len(keep),passed=len(r),finite_p=int(np.isfinite(r.pvalue).sum()),finite_q=int(np.isfinite(r.padj).sum()),significant=r.index[r.padj<.05].tolist(),sha256=hashlib.sha256(out.read_bytes()).hexdigest(),pydeseq2=pydeseq2.__version__,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,seconds=round(time.monotonic()-start,2),peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    with (T/(name+'.json')).open('x') as f:json.dump(rec,f,indent=2)
    print(name,rec['passed'],rec['finite_q'],len(rec['significant']),rec['seconds'],flush=True)

if __name__=='__main__':
    if pydeseq2.__version__!='0.5.4':raise ValueError('expected 0.5.4')
    route=sys.argv[1];T.mkdir(exist_ok=True);plan,tasks=design(route)
    if sys.argv[2:]==['plan']:print(plan.to_string(index=False));sys.exit()
    if len(sys.argv)!=2:raise ValueError('usage: models.py <route> [plan]')
    plan.to_csv(T/f'{route}_plan.tsv',sep='\t',mode='x',index=False)
    for task in tasks:fit(*task)
