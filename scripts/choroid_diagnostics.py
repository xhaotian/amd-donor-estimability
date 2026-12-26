"""Audit the original all-cell diagnostic; also quantify the effect of harmonizing eligibility."""
import csv, gzip, resource, sys
import numpy as np
import pandas as pd
from scipy import stats
from rebuild import DATA, ANN, ROUTES, OUT, check, confirm, save

EXPR=DATA/'GSE183320_all_normalized_expression_data.csv.gz'

def diagnostic(smoke=False):
    confirm([ANN,EXPR]);meta=pd.read_csv(ANN).set_index('barcode');support=pd.read_csv(OUT/'choroid_support.tsv',sep='\t');raw=pd.read_csv(OUT/'choroid_counts.tsv.gz',sep='\t',index_col=0,keep_default_na=False)
    features=[];pieces={};eligible={};indices={};samples={};discordance=0
    with gzip.open(EXPR,'rb') as f:
        ids=[s.replace('.1_','-1_',1) for s in f.readline().decode().strip().split(',')[1:]]
        check(len(set(ids))==len(ids) and set(ids)==set(meta.index),'normalized cell identity');meta=meta.loc[ids]
        for r in ROUTES:
            for d in ['control','nAMD']:
                a=meta.celltype.eq(r)&meta.disease_status.eq(d);b=a&meta.library.isin(support.loc[support.eligible&support.route.eq(r),'donor']);indices[r,d,'all']=np.flatnonzero(a);indices[r,d,'selected']=np.flatnonzero(b)
            eligible[r]=all(np.array_equal(indices[r,d,'selected'],indices[r,d,'all']) for d in ['control','nAMD'])
            for mode in (['all'] if eligible[r] else ['all','selected']):pieces[r,mode]=[]
        byunit={u:np.flatnonzero((meta.library+'__'+meta.celltype).eq(u)) for u in raw.columns}
        n=0
        while True:
            lines=[]
            for _ in range(128):
                line=f.readline()
                if not line:break
                symbol,expr=line.split(b',',1);features.append(next(csv.reader([symbol.decode()]))[0]);v=np.fromstring(expr,sep=',');check(len(v)==len(ids) and np.isfinite(v).all() and v.min()>=0,'normalized values');lines.append(v)
            if not lines:break
            x=np.stack(lines);j=n+len(x);keys=[v.replace('-','.') for v in features[n:j]]
            check(raw.index[n:j].tolist()==keys,'source order/name mismatch');present=np.stack([(x[:,idx]>0).any(axis=1) for idx in byunit.values()],axis=1);discordance+=np.count_nonzero(present!=(raw.iloc[n:j].values>0))
            for (r,mode),lst in pieces.items():
                a=x[:,indices[r,'nAMD',mode]];b=x[:,indices[r,'control',mode]];test=stats.mannwhitneyu(a,b,axis=1,alternative='two-sided',method='asymptotic');logfc=np.log2((np.expm1(a).mean(axis=1)+1e-8)/(np.expm1(b).mean(axis=1)+1e-8));lst.append(np.c_[logfc,test.pvalue]);samples[r,mode]=(a.shape[1],b.shape[1])
            n=j
            if smoke:break
    print('features, units, detection mismatches',n,len(byunit),discordance,flush=True);check(discordance==0,'nonzero mismatch across representations')
    if smoke:return
    check(n==len(raw) and len(set(features))==n and raw.index.is_unique,'feature map')
    feature_map=pd.DataFrame({'feature':raw.index,'normalized_feature':features});save(feature_map,'choroid_feature_map.tsv.gz')
    for (r,mode),lst in pieces.items():
        x=np.vstack(lst);p=x[:,1];q=stats.false_discovery_control(p);case,ref=samples[r,mode];frame=feature_map.assign(logFC=x[:,0],p=p,q=q,n_case=case,n_ref=ref);save(frame,f'{r}_diagnostic_{mode}.tsv.gz');print(r,mode,case,ref,sum(q<.05),flush=True)

if __name__=='__main__':
    diagnostic(sys.argv[1:]==['smoke']);print('peak KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
