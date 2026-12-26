"""Reconstruct analytical units without reading legacy statistics. Python 3.13, NumPy 2."""
import collections, gzip, hashlib, io, json, resource, sys, tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

W=Path(__file__).resolve().parents[1]
import os
DATA=Path(os.environ['GEO_DIR']).resolve()
META=W/'reference/retina.tsv'
REF=W/'reference/nuclei.tsv.gz'
TAR=DATA/'GSE183320_RAW_https8.tar'
ANN=DATA/'GSE183320_all_metadata.csv.gz'
OUT=W/'rebuild'
ROUTES=['artery','choriocapillaris','vein','pericyte']
MODULES={'rod':'RHO SAG PDE6G RCVRN CNGB1 PPEF2','retinal_state':'NEDD4L FGF1 PTPRD NLGN1 PDE5A CACNA2D1','adhesion':'ANGPTL1 COLEC12 VWC2 CDH2 GPC6','choroid_context':'CCND1 NRP1'}

def check(ok,what):
    if not ok:raise ValueError(what)

def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def confirm(paths):
    hashes={f:d for d,f in [line.split() for line in (W/'inputs.sha256').read_text().splitlines()]}
    for path in paths:check(digest(path)==hashes[path.name],str(path))

def save(frame,name):
    frame.to_csv(OUT/name,sep='\t',index=False,mode='x',compression={'method':'gzip','mtime':0} if name.endswith('.gz') else None)

def retina():
    d=DATA;mtx=d/'GSE221042_data.mtx.gz';anno=d/'GSE221042_sample_annotations.csv.gz';gene=d/'GSE221042_genes.csv.gz'
    confirm([REF,META,mtx,anno,gene]);obs=pd.read_csv(anno,index_col=0);gn=pd.read_csv(gene,header=None,index_col=0)[1]
    genes=gn.str.extract(r'^(.+) \((ENSG\d+)\)$');genes.columns=['symbol','feature'];check(genes.notna().all().all() and genes.feature.is_unique,'gene identifiers')
    suffix=obs.groupby(level=0).cumcount();ids=pd.Index([k if not v else f'{k}-{v}' for k,v in zip(obs.index,suffix)]);check(ids.is_unique,'barcode disambiguation')
    rows=pd.read_csv(REF,sep='\t',dtype=str);ref_idx=ids.get_indexer(rows.id);check((ref_idx>=0).all() and (np.diff(ref_idx)>0).all(),'reference keys')
    check(np.array_equal(obs.iloc[ref_idx][['sample_labels','condition_labels']].values,rows[['donor','condition']].values),'donor labels')
    mt=gn.str.upper().str.startswith('MT-').values;sel=rows.cluster.isin(['4','7','14']).values;subset=np.flatnonzero(sel);mask=np.zeros(len(obs),bool);mask[ref_idx[sel]]=True
    detected=np.zeros(len(obs),int);total=detected.copy();mito=detected.copy();focus=[];nz=0
    with gzip.open(mtx,'rb') as f:
        header=f.readline();line=f.readline()
        while line.startswith(b'%'):line=f.readline()
        dims=list(map(int,line.split()));check(dims[:2]==[len(obs),len(genes)],'matrix axes')
        while buf:=f.read(12000000):
            t=np.fromstring(buf+f.readline(),dtype=np.int32,sep=' ').reshape(-1,3);nz+=len(t);i,j,v=t.T;i=i-1;j=j-1
            detected+=np.bincount(i,minlength=len(obs));total+=np.bincount(i,weights=v,minlength=len(obs)).astype(int);mito+=np.bincount(i,weights=v*mt[j],minlength=len(obs)).astype(int)
            focus.append(t[mask[i]])
    check(nz==dims[2],'nnz');ok=(detected>=300)&(detected<=8000)&(total<=50000)&(100*mito<=5*total);check(np.array_equal(np.flatnonzero(ok),ref_idx),'QC')
    i,j,v=np.vstack(focus).T;del focus;matrix=sparse.csr_matrix((v.astype(np.int64),(i-1,j-1)),shape=(len(obs),len(genes)))[mask];k=len(rows);labels=rows.cluster
    count=pd.crosstab(rows.donor,rows.cluster);save(pd.crosstab(rows.cluster,rows.condition).reset_index(),'cluster_composition.tsv')
    meta=pd.read_csv(META,sep='\t').set_index('donor_id');pop=obs.groupby('sample_labels').condition_labels
    check(meta.index.is_unique and set(meta.index)==set(count.index)==set(pop.groups) and pop.nunique().eq(1).all(),'donor universe or missing QC')
    check(meta.cell_or_nucleus_count.is_unique and (meta.cell_or_nucleus_count==pop.size().loc[meta.index]).all() and (meta.analysis_condition==pop.first().loc[meta.index]).all(),'metadata mapping')
    design=meta[['analysis_condition','reported_sex','age','cell_or_nucleus_count']].rename(columns={'analysis_condition':'condition'});design['post_QC']=count.sum(axis=1)
    for c in ['4','7','14']:design['n'+c]=count[c]
    design['eligible']=design.condition.isin(['Healthy','wAMD']) & (design.n7>=20);design.index.name='donor';save(design.reset_index(),'retina_support.tsv')
    sub=rows.iloc[subset].reset_index(drop=True)
    eligible=design[design.eligible].reset_index().sort_values(['condition','donor']);cells=sub.cluster.eq('7')&sub.donor.isin(eligible.donor)
    m=matrix[cells.values];group=sub[cells];pbulk=pd.DataFrame({d:m[group.donor.eq(d).values].sum(axis=0).A1 for d in eligible.donor},index=genes.feature)
    save(pbulk.reset_index(),'retina_counts.tsv.gz');save(genes,'retina_features.tsv.gz')
    doses=[]
    for t in [1,5,10,19,20,23,24,30,50,100]:
        e=design[design.condition.isin(['Healthy','wAMD'])&(design.n7>=t)];case=e.condition.eq('wAMD');female=e.reported_sex.eq('F');x=np.c_[np.ones(len(e)),case,female];rank=np.linalg.matrix_rank(x)
        doses.append([t,sum(~case),sum(case),rank,np.array_equal(case,female),','.join(sorted(e.index))])
    save(pd.DataFrame(doses,columns=['min_n','healthy','wAMD','rank_of_3','female_equals_case','donors']),'retina_thresholds.tsv')
    modules=[]
    for name,ls in MODULES.items():
        ix=[]
        for symbol in ls.split():
            pos,=np.flatnonzero(genes.symbol.eq(symbol));ix.append(pos)
        score=np.log1p(matrix[:,ix].toarray()).mean(axis=1)
        for d in design.index[design.condition=='wAMD']:
            a,b=[score[(sub.donor==d)&(sub.cluster==cl)] for cl in ['7','4']]
            if len(a) and len(b):modules.append([d,name,ls,len(a),len(b),a.mean(),b.mean(),a.mean()-b.mean(),min(len(a),len(b))>=20])
    save(pd.DataFrame(modules,columns=['donor','module','genes','n7','n4','mean7','mean4','delta','both_at_least_20']),'paired.tsv')
    case=group.condition.eq('wAMD').values;n=sum(case);b=sum(~case);check(min(n,b)>0,'empty diagnostic arm')
    y=m.astype(np.float32);y.data/=np.repeat(y.sum(axis=1).A1/np.float32(1e4),np.diff(y.indptr));y.data=np.log1p(y.data);y=y.tocsc();zs=[];lfc=[]
    for j in range(0,y.shape[1],256):
        block_y=y[:,j:j+256].toarray();rr=stats.rankdata(block_y,axis=0);zs.extend((rr[case].sum(axis=0)-n*(n+b+1)/2)/np.sqrt(n*b*(n+b+1)/12))
        av=[np.expm1(block_y[mask].mean(axis=0,dtype=np.float64))+1e-9 for mask in [case,~case]];lfc.extend(np.log2(av[0]/av[1]))
    p=2*stats.norm.sf(np.abs(zs));q=stats.false_discovery_control(p);save(genes.assign(logFC=lfc,p=p,q=q),'nuclear_diagnostic.tsv.gz')
    print('QC rows, clusters, eligible donors, tested and diagnostic q<0.05:',k,len(np.unique(labels)),len(eligible),len(p),sum(q<.05))

def choroid():
    confirm([ANN,TAR]);ann=pd.read_csv(ANN);mapping=ann.set_index('barcode');check(mapping.index.is_unique,'metadata IDs');seen=set();counts={};cells=collections.Counter();genes=None;donors=set()
    with tarfile.open(TAR,'r') as tf:
        for member in tf.getmembers():
            if not member.name.endswith('_counts.csv.gz'):continue
            with gzip.GzipFile(fileobj=io.BytesIO(tf.extractfile(member).read())) as f:
                head=f.readline().decode().strip().split(',');check(head[:8]==['barcode','disease_status','MMP9_rs4810482','celltype','library','age','sex','PMI'],'columns')
                if genes is None:genes=head[8:];check(len(genes)==len(set(genes)),'duplicate raw feature')
                check(head[8:]==genes,'gene order');labels=set()
                for line in f:
                    row=line.split(b',',8);key,d,_,r,lib,age,sex,_=[v.decode() for v in row[:8]];labels.add((lib,d,age,sex))
                    check(key not in seen and key in mapping.index,'barcode');seen.add(key)
                    check([mapping.at[key,k] for k in ['library','disease_status','celltype','sex']]==[lib,d,r,sex] and int(age)==int(mapping.at[key,'age']),'annotation '+key)
                    if r not in ROUTES:continue
                    ident=lib+'__'+r;v=np.fromstring(row[8],sep=',',dtype=np.int64);check(len(v)==len(genes) and v.min()>=0,'counts format')
                    if ident not in counts:counts[ident]=np.zeros(len(genes),dtype=np.int64)
                    counts[ident]+=v;cells[ident]+=1
                check(len(labels)==1 and lib not in donors and member.name.endswith('_'+lib+'_counts.csv.gz'),'mixed donor');donors.add(lib)
    check(seen==set(mapping.index),'missing cells');out=[]
    for lib,g in ann.groupby('library'):
        d,=g.disease_status.unique()
        for r in ROUTES:
            key=lib+'__'+r;n=cells[key];check(n==sum(g.celltype==r),'route count');out.append([key,lib,d,r,n,n>=20 and d in ['control','nAMD']])
    frame=pd.DataFrame(out,columns=['unit','donor','condition','route','cells','eligible']);save(frame,'choroid_support.tsv');save(pd.DataFrame(counts,index=pd.Index(genes,name='feature')).reset_index(),'choroid_counts.tsv.gz')
    print('choroid donors, barcodes, features, eligible units',len(donors),len(seen),len(genes),sum(frame.eligible))

if __name__=='__main__':
    op,=sys.argv[1:];OUT.mkdir(exist_ok=True);{'retina':retina,'choroid':choroid}[op]();print('peak KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
