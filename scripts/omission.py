"""All-feature donor omission, without cached statistics. Welch inference only with >=2 per arm."""
import gzip, sys, resource
import numpy as np
import pandas as pd
from scipy import stats
from rebuild import ROUTES,OUT,save,check

TARGETS={'artery':'SPOCK2','vein':'PPBP'}

def run():
    support=pd.read_csv(OUT/'choroid_support.tsv',sep='\t');raw=pd.read_csv(OUT/'choroid_counts.tsv.gz',sep='\t',index_col=0,keep_default_na=False)
    target=[];summary=[];nrows=0
    with gzip.open(OUT/'omission_all_features.tsv.gz','xt',compresslevel=3) as stream:
        for route in ROUTES:
            s=support[support.eligible & support.route.eq(route)].sort_values(['condition','donor']);mat=raw[s.unit].T.to_numpy(dtype=float);tot=mat.sum(axis=1,keepdims=True);check((tot>0).all(),'library');y=np.log2(1+mat*1e6/tot);case=s.condition.eq('nAMD').values
            for drop in ['none',*s.donor]:
                keep=s.donor.ne(drop).values;a=y[case&keep];b=y[~case&keep];na,nb=len(a),len(b);check(min(na,nb)>0,'empty arm');diff=a.mean(axis=0)-b.mean(axis=0)
                se,low,high,p,q=np.full((5,len(diff)),np.nan)
                if min(na,nb)>=2:
                    va=a.var(axis=0,ddof=1)/na;vb=b.var(axis=0,ddof=1)/nb;ok=(va+vb)>0;se=np.sqrt(va+vb)
                    df=(va[ok]+vb[ok])**2/(va[ok]**2/(na-1)+vb[ok]**2/(nb-1));p[ok]=2*stats.t.sf(np.abs(diff[ok]/se[ok]),df);q[ok]=stats.false_discovery_control(p[ok]);radius=stats.t.ppf(.975,df)*se[ok];low[ok]=diff[ok]-radius;high[ok]=diff[ok]+radius
                result=pd.DataFrame(dict(cell_type=route,dropped_donor=drop,gene=raw.index,effect_log2CPM_difference=diff,SE=se,CI_low=low,CI_high=high,P=p,FDR=q,n_case_donors=na,n_control_donors=nb))
                result.to_csv(stream,sep='\t',index=False,header=nrows==0);nrows+=len(result)
                if route in TARGETS:target.append(result[result.gene.eq(TARGETS[route])])
                summary.append([route,drop,na,nb,len(p),np.isfinite(p).sum(),np.sum(q<.05)])
            print(route,nrows,flush=True)
    save(pd.concat(target),'omission_targets.tsv');save(pd.DataFrame(summary,columns=['route','omitted','n_case','n_ref','n_features','finite_P','BH_below_05']),'omission_families.tsv')
    print('total',nrows,'peak KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
if __name__=='__main__':run()
