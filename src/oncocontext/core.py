"""Cohort-local pair audit using established association tests."""
from itertools import combinations
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, chi2
from scipy.optimize import minimize
from scipy.special import expit

ALIASES={'MLLT4':'AFDN','LARGE':'LARGE1','HIST1H2BC':'H2BC4','PARK2':'PRKN','CDKN2AP14ARF':'CDKN2A','CDKN2AP16INK4A':'CDKN2A'}
LAYERS=['naive','dedup','masked','burden','cmh','joint']
CAP=8.0

def bh(p):
    p=np.asarray(p,dtype=float); out=np.full(p.shape,np.nan); ok=np.flatnonzero(np.isfinite(p)); v=p[ok]
    if np.any((v<0)|(v>1)): raise ValueError('Invalid p value')
    order=np.argsort(v,kind='stable'); n=len(v)
    if n: out[ok[order]]=np.minimum(1,np.minimum.accumulate((v[order]*n/np.arange(1,n+1))[::-1])[::-1])
    return out

def canonical(symbol,entrez,mapping):
    symbol=str(symbol).upper(); return mapping.get(str(entrez),ALIASES.get(symbol,symbol))

def deduplicate(s):
    return s.sort_values(['is_primary_rank','SAMPLE_ID'],kind='stable').drop_duplicates('PATIENT_ID').index.to_numpy()

def cells(a,b):
    return np.bincount(2*np.asarray(a,dtype=int)+np.asarray(b,dtype=int),minlength=4).reshape(2,2)

def estimable(a,b):
    return len(a)>0 and 0<a.sum()<len(a) and 0<b.sum()<len(b)

def bounded(value): return float(np.clip(value,-CAP,CAP))

def fisher(a,b):
    t=cells(a,b)
    if not estimable(a,b): return np.nan,np.nan,False
    p=fisher_exact(t).pvalue; u=t.astype(float)+(0.5 if np.any(t==0) else 0)
    log=np.log2(u[0,0]*u[1,1]/(u[0,1]*u[1,0]))
    return float(p),bounded(log),bool(abs(log)>CAP or np.any(t==0))

def cmh(a,b,groups):
    num=var=top=bottom=0.
    for g in np.unique(groups):
        t=cells(a[groups==g],b[groups==g]); n=t.sum(); r=t.sum(1); c=t.sum(0)
        if n<=1 or min(*r,*c)==0: continue
        num+=t[1,1]-r[1]*c[1]/n; var+=float(r[0])*r[1]*c[0]*c[1]/(n*n*(n-1)); top+=t[0,0]*t[1,1]/n; bottom+=t[0,1]*t[1,0]/n
    if var<=0: return np.nan,np.nan,False
    log=np.log2(top/bottom) if min(top,bottom)>0 else (np.inf if top>0 else -np.inf)
    return float(chi2.sf(num*num/var,1)),bounded(log),bool(abs(log)>CAP)

def _fit(x,y):
    # Stable likelihood and gradient, including separated observations.
    # Compress identical design rows and outcomes; likelihood is unchanged.
    design, inv=np.unique(np.column_stack([x,y]),axis=0,return_inverse=True)
    count=np.bincount(inv); x=design[:,:-1]; y=design[:,-1]; sign=1-2*y
    def objective(w):
        z=sign*(x@w); return float(count@np.logaddexp(0,z)),x.T@(count*sign*expit(z))
    w=np.zeros(x.shape[1]); positives=count@y; w[0]=np.log((positives+.5)/(count.sum()-positives+.5))
    bounds=[(-40,40)]*len(w)
    fit=minimize(objective,w,jac=True,method='L-BFGS-B',bounds=bounds,options={'ftol':1e-13,'gtol':1e-8,'maxiter':1000,'maxls':50})
    # A line-search stop at machine precision is acceptable only when the
    # box-projected gradient independently confirms approximate stationarity.
    def stationary(f):
        grad=objective(f.x)[1]; grad=np.where(((f.x<=-39.999999)&(grad>0))|((f.x>=39.999999)&(grad<0)),0,grad)
        return np.isfinite(f.fun) and np.max(abs(grad))<=1e-3
    if not stationary(fit):
        retry=minimize(objective,fit.x,jac=True,method='SLSQP',bounds=bounds,options={'ftol':1e-12,'maxiter':1000})
        if stationary(retry): fit=retry
        elif not stationary(fit): return np.nan,np.nan,False
    return float(fit.fun),float(fit.x[-1]),bool(np.any(abs(fit.x)>39.9))

def symmetric_lrt(a,b,cov):
    """Average directional LRT statistics; chi-square(1) working approximation."""
    a=np.asarray(a,dtype=float); b=np.asarray(b,dtype=float)
    if not estimable(a,b): return np.nan,np.nan,False,np.nan,np.nan
    x=np.column_stack([np.ones(len(a)),cov]); stats=[]; logs=[]; flags=[]
    for y,z in [(a,b),(b,a)]:
        n,_,f0=_fit(x,y); alt,coef,f1=_fit(np.column_stack([x,z]),y)
        if not np.isfinite(n+alt): return np.nan,np.nan,False,np.nan,np.nan
        stats.append(max(0,2*(n-alt))); logs.append(coef/np.log(2)); flags.append(f0 or f1)
    log=float(np.mean(logs)); p=chi2.sf(np.mean(stats),1)
    return float(p),bounded(log),bool(any(flags) or any(abs(v)>CAP for v in logs)),float(chi2.sf(stats[0],1)),float(chi2.sf(stats[1],1))

def known_subtype(s): return ~s.isin(['','NC','Unk/ND','Unknown','NA','N/A','nan']) & s.notna()

def load_cohort(root,study,panels,mapping,genes):
    s=pd.read_csv(root/'cohorts'/f'{study}_samples.csv',keep_default_na=False)
    m=pd.read_csv(root/'cohorts'/f'{study}_driver_mutations.csv',dtype={'CANON_ENTREZ':str},keep_default_na=False)
    if s.SAMPLE_ID.duplicated().any() or (s.PATIENT_ID=='').any() or not set(m.SAMPLE_ID)<=set(s.SAMPLE_ID): raise ValueError('Invalid sample/patient identity')
    if not set(s.PANEL_ID)<=set(panels)|{'WXS'}: raise ValueError('Unknown panel')
    m['gene']=[canonical(g,e,mapping) for g,e in zip(m.CANON_SYMBOL,m.CANON_ENTREZ)]; m['row']=m.SAMPLE_ID.map(dict(zip(s.SAMPLE_ID,s.index)))
    gi={g:i for i,g in enumerate(genes)}; n=len(s)
    coverage=np.array([[p=='WXS' or g in panels[p] for g in genes] for p in s.PANEL_ID],dtype=bool)
    x=np.zeros((n,len(genes)),dtype=bool); inside=m.gene.isin(gi); mm=m[inside]; x[mm.row.to_numpy(),mm.gene.map(gi).to_numpy()]=True
    bad=m[inside & ~np.array([p=='WXS' or g in panels[p] for p,g in zip(s.PANEL_ID.iloc[m.row],m.gene)])]
    masked=x&coverage; ids=deduplicate(s)
    return s,x,coverage,masked,ids,{'mutation_rows':len(m),'off_panel_rows':len(bad),'off_panel_symbols':bad.gene.value_counts().to_dict(),'alias_rows_changed_in_input':int((m.CANON_SYMBOL!=m.gene).sum()),'outside_universe_rows':int((~inside).sum()),'dedup_reference_agreement':set(s.SAMPLE_ID.iloc[ids])==set(s.loc[s.IS_DEDUP,'SAMPLE_ID']) if 'IS_DEDUP' in s else None}

def classify(r,alpha=.05):
    def sig(l): return np.isfinite(r[l+'_q']) and r[l+'_q']<=alpha
    def changed(a,b): return sig(a) and np.isfinite(r[b+'_q']) and (not sig(b) or np.sign(r[a+'_log2or'])!=np.sign(r[b+'_log2or']))
    if any(not np.isfinite(r[l+'_q']) for l in LAYERS): return 'Not fully estimable'
    if changed('naive','dedup'): return 'Multi-Sample Inflated'
    if changed('dedup','masked') or (sig('masked') and not sig('dedup')): return 'Panel-Coverage Sensitive'
    if not sig('masked'): return 'Not significant at masked layer'
    b=changed('masked','burden'); c=changed('masked','cmh'); j=changed('masked','joint')
    if b and c: return 'Burden & Subtype Sensitive'
    if b: return 'Burden-Driven'
    if c: return 'Subtype-Confounded'
    if j: return 'Jointly Attenuated'
    return 'Robust' if sig('naive') and sig('dedup') and all(np.sign(r[l+'_log2or'])==np.sign(r['masked_log2or']) for l in LAYERS) else 'Other audit trajectory'

def run(root,out):
    root=Path(root);out=Path(out)
    if out.exists() and any(out.iterdir()): raise FileExistsError(f'Output directory is not empty: {out}')
    out.mkdir(parents=True,exist_ok=True)
    definitions=json.loads((root/'panel_definitions.json').read_text()); mapping={str(x['entrez_id']):ALIASES.get(x['hugo_symbol'].upper(),x['hugo_symbol'].upper()) for v in definitions.values() for x in v}
    panels={k:{mapping[str(x['entrez_id'])] for x in v} for k,v in definitions.items()}; genes=sorted(set().union(*panels.values())); gi={g:i for i,g in enumerate(genes)}
    pairs=pd.read_csv(root/'pairs.csv'); rows=[]; qc={}
    for study,pairset in pairs.groupby('study_id',sort=True):
        if Path(study).name!=study or '/' in study or '\\' in study: raise ValueError('Invalid study ID')
        s,x,c,m,ids,info=load_cohort(root,study,panels,mapping,genes); n=len(s); group=s.SUBTYPE_HARM.to_numpy(); known=known_subtype(s.SUBTYPE_HARM).to_numpy(); total=m.sum(1)
        info.update(samples=n,patients=len(ids),known_subtype_patients=int(known[ids].sum()),universe_genes=len(genes),panel_sizes={p:int(c[s.PANEL_ID==p][0].sum()) for p in s.PANEL_ID.unique()},median_universe_burden=float(np.median(total[ids])),median_reported_total=float(np.median(s.TOTAL_MUT_GENES.iloc[ids])))
        info['long_gene_mutated_patients']={g:int(m[ids,gi[g]].sum()) for g in ['MUC16','DNAH11','USH2A'] if g in gi}
        qc[study]=info; seen=set()
        for g1,g2 in pairset[['g1','g2']].itertuples(index=False,name=None):
            g1,g2=sorted([g1,g2]); key=(g1,g2)
            if g1==g2 or key in seen: raise ValueError('Duplicate/self pair')
            seen.add(key); i,j=gi[g1],gi[g2]; sel=ids[c[ids,i]&c[ids,j]]; ks=sel[known[sel]]
            a,b=m[sel,i],m[sel,j]; ak,bk=m[ks,i],m[ks,j]
            burden=np.log1p(total[sel]-a.astype(int)-b.astype(int)); bkburden=np.log1p(total[ks]-ak.astype(int)-bk.astype(int)); dummy=pd.get_dummies(group[ks],dtype=float).to_numpy()[:,1:]
            f1=fisher(x[:,i],x[:,j]); f2=fisher(x[ids,i],x[ids,j]); f3=fisher(a,b); f4=symmetric_lrt(a,b,burden[:,None]); f5=cmh(ak,bk,group[ks]); f6=symmetric_lrt(ak,bk,np.column_stack([bkburden,dummy])); matched=fisher(ak,bk); matched_b=symmetric_lrt(ak,bk,bkburden[:,None])
            r={'study_id':study,'pair':g1+'::'+g2,'g1':g1,'g2':g2,'coverage_fraction':len(sel)/len(ids),'n_naive':n,'n_dedup':len(ids),'n_masked':len(sel),'n_burden':len(sel),'n_cmh':len(ks),'n_joint':len(ks),'masked_both':int((a&b).sum()),'masked_g1':int(a.sum()),'masked_g2':int(b.sum()),'matched_fisher_p':matched[0],'matched_fisher_log2or':matched[1],'matched_burden_p':matched_b[0],'matched_burden_log2or':matched_b[1]}
            for l,v in zip(LAYERS,[f1,f2,f3,f4,f5,f6]):
                r.update({l+'_p':v[0],l+'_log2or':v[1],l+'_bounded_or':v[2]})
                if len(v)==5:r.update({l+'_p_g1_response':v[3],l+'_p_g2_response':v[4]})
            rows.append(r)
        print(f'{study}: {len(seen)} pairs',flush=True)
    df=pd.DataFrame(rows)
    for l in LAYERS: df[l+'_q']=df.groupby('study_id')[l+'_p'].transform(bh)
    for l in ['matched_fisher','matched_burden']: df[l+'_q']=df.groupby('study_id')[l+'_p'].transform(bh)
    df['audit_category']=df.apply(classify,axis=1);
    for l in LAYERS:
        df[l+'_significant']=df[l+'_q'].notna() & (df[l+'_q']<=.05)
    df['subtype_subset_significance_change']=df['masked_significant'] != (df['matched_fisher_q']<=.05)
    df['subtype_matched_significance_change']=(df['matched_fisher_q']<=.05) != df['cmh_significant']
    df['joint_matched_burden_significance_change']=(df['matched_burden_q']<=.05) != df['joint_significant']
    df.to_csv(out/'pairs.csv',index=False)
    replication=[]
    for a,b in combinations(sorted(qc),2):
        left=df[df.study_id==a].set_index('pair'); right=df[df.study_id==b].set_index('pair'); shared=left.index.intersection(right.index)
        for l in LAYERS:
            u=left.loc[shared];v=right.loc[shared]; ok=u[l+'_q'].notna()&v[l+'_q'].notna();u=u[ok];v=v[ok]; p=u[l+'_q']<=.05;q=v[l+'_q']<=.05; same=np.sign(u[l+'_log2or'])==np.sign(v[l+'_log2or']); hit=p&q&same
            replication.append({'study_a':a,'study_b':b,'layer':l,'shared_estimable':len(u),'union_significant':int((p|q).sum()),'same_direction_significant':int(hit.sum()),'opposite_direction_significant':int((p&q&~same).sum()),'replicated_pairs':';'.join(u.index[hit])})
    pd.DataFrame(replication).to_csv(out/'replication.csv',index=False)
    summary={'cohorts':qc,'significant':{k:{l:int((v[l+'_q']<=.05).sum()) for l in LAYERS} for k,v in df.groupby('study_id')},'categories':df.groupby(['study_id','audit_category']).size().unstack(fill_value=0).to_dict(orient='index'),'pairs':len(df),'replication':replication}
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False),encoding='utf-8')
    return df,summary
