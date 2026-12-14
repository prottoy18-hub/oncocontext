"""Render association audit figures and a self-contained explorer from result tables."""
import argparse
import html
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
LAYERS = ['naive','dedup','masked','burden','cmh','joint']
LABELS = ['Naive','Deduplicated','Panel masked','Burden LRT','Subtype CMH','Joint LRT']
SHORT = ['Naive','Dedup.','Masked','Burden','CMH','Joint']
COLORS = ['#0072B2','#D55E00','#009E73']
MARKERS = ['o','s','^']
REAL_NAMES = {'brca_tcga_pan_can_atlas_2018':'TCGA WES','brca_metabric':'METABRIC','breast_msk_2018':'MSK-IMPACT'}


def names(summary):
    keys = list(summary['cohorts'])
    return {k:REAL_NAMES.get(k,k.replace('synthetic_', 'Synthetic ')) for k in sorted(keys,key=lambda k:list(REAL_NAMES).index(k) if k in REAL_NAMES else len(REAL_NAMES))}


def save(fig, name, out, synthetic):
    if synthetic:
        fig.text(.5,.012,'Worked example • simulated inputs',ha='center',fontsize=6.5,color='#555555')
    fig.savefig(out/(name+'.svg'),facecolor='white',metadata={'Date':None,'Title':name.replace('_',' ')})
    fig.savefig(out/(name+'.pdf'),facecolor='white',metadata={'CreationDate':None,'ModDate':None,'Title':name.replace('_',' ')})
    fig.savefig(out/(name+'.png'),dpi=600,facecolor='white',metadata={'Software':'Matplotlib','Title':name.replace('_',' ')})
    plt.close(fig)


def figures(df, summary, out, synthetic):
    out.mkdir(parents=True,exist_ok=True)
    labels=names(summary); studies=list(labels); n=len(studies)
    if n!=3: raise ValueError('Overview requires three cohorts; the explorer supports arbitrary cohort counts.')
    available={f.name for f in font_manager.fontManager.ttflist}
    font=next(f for f in ['Arial','Liberation Sans','DejaVu Sans'] if f in available)
    plt.rcParams.update({'font.family':font,'font.size':7,'axes.labelsize':7.5,'axes.labelweight':'bold','axes.titlesize':7.5,'axes.titleweight':'bold','axes.linewidth':.8,'axes.edgecolor':'#111111','axes.spines.top':True,'axes.spines.right':True,'xtick.direction':'out','ytick.direction':'out','xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6,'legend.frameon':False,'pdf.fonttype':42,'svg.fonttype':'none','lines.linewidth':1.25,'lines.markersize':4,'text.color':'#111111'})
    fig,ax=plt.subplots(2,2,figsize=(180/25.4,160/25.4));fig.subplots_adjust(left=.105,right=.97,bottom=.16 if synthetic else .14,top=.94,wspace=.54,hspace=.68)
    a,b,c,d=ax.flat
    for p,t in zip(ax.flat,['a  Cohort composition','b  Significant associations','c  Pair effect estimates','d  Shared significant pairs']): p.set_title(t,loc='left',pad=7)
    source=[]
    w=.24; mx=max(summary['cohorts'][k]['samples'] for k in studies)
    for i,k in enumerate(studies):
        q=summary['cohorts'][k]
        for j,field in enumerate(['samples','patients','known_subtype_patients']):
            v=q[field];a.bar(i+(j-1)*w,v,width=w*.9,color=COLORS[i],alpha=[.35,.70,1][j],edgecolor='#111111',linewidth=.45,hatch=['//','','..'][j]);a.text(i+(j-1)*w,v+mx*.022,str(v),ha='center',fontsize=5.4,rotation=90);source.append({'panel':'a','cohort':k,'measure':field,'value':v})
    a.set_xticks(range(n),list(labels.values()));a.set_ylim(0,mx*1.24);a.set_ylabel('Number of samples / patients');a.set_xlabel('Cohort')
    a.legend(handles=[Patch(facecolor='#d0d0d0',edgecolor='#111',hatch='//',label='Sequenced'),Patch(facecolor='#999',edgecolor='#111',label='Deduplicated'),Patch(facecolor='#555',edgecolor='#111',hatch='..',label='Known subtype')],loc='upper center',bbox_to_anchor=(.5,-.27),ncol=3,columnspacing=.7,handlelength=1)
    for i,k in enumerate(studies):
        v=[summary['significant'][k][l] for l in LAYERS];b.bar(np.arange(6)+(i-1)*.24,v,width=.22,color=COLORS[i],edgecolor='#111111',linewidth=.35,label=labels[k]);source.extend({'panel':'b','cohort':k,'measure':l,'value':x} for l,x in zip(LAYERS,v))
    b.set_xticks(range(6),SHORT,rotation=25,ha='right');b.set_ylabel('Pairs with q ≤ 0.05');b.set_xlabel('Audit layer');b.set_ylim(0,max(1,max(summary['significant'][k][l] for k in studies for l in LAYERS)*1.15));b.yaxis.set_major_locator(MaxNLocator(integer=True));b.legend(loc='upper center',bbox_to_anchor=(.5,-.39),ncol=3,columnspacing=.8,handlelength=1.4)
    first=df[df.study_id==studies[0]].set_index('pair'); selected=['SIM_A::SIM_B','SIM_C::SIM_D'] if synthetic else ['GATA3::TP53','MUC16::USH2A'];selected=[p for p in selected if p in first.index]
    for i,p in enumerate(selected):
        r=first.loc[p]; yy=[r[l+'_log2or'] for l in LAYERS];c.plot(range(6),yy,color=COLORS[i],marker=MARKERS[i],label=p.replace('::',' / '))
        for j,l in enumerate(LAYERS):
            if pd.notna(r[l+'_log2or']) and not r[l+'_significant']: c.scatter(j,yy[j],marker=MARKERS[i],s=19,facecolor='white',edgecolor=COLORS[i],linewidth=.9,zorder=4)
            source.append({'panel':'c','cohort':studies[0],'pair':p,'measure':l,'value':yy[j],'q':r[l+'_q']})
    c.axhline(0,color='#777',ls='--',lw=.7);c.set_xticks(range(6),SHORT,rotation=25,ha='right');c.set_xlabel('Audit layer');c.set_ylabel('Reported log₂ odds ratio');c.legend(loc='center right',frameon=True,facecolor='white',edgecolor='none')
    from itertools import combinations
    reps=pd.DataFrame(summary['replication']); combo=list(combinations(studies,2)); maxrep=0
    for i,(u,v) in enumerate(combo):
        sub=reps[((reps.study_a==u)&(reps.study_b==v))|((reps.study_a==v)&(reps.study_b==u))].set_index('layer')
        for j,l in enumerate(['naive','joint']):
            z=int(sub.loc[l,'same_direction_significant']);maxrep=max(maxrep,z);d.barh(i+(j-.5)*.32,z,height=.28,color=COLORS[j],hatch=['','//'][j],edgecolor='#111',linewidth=.45);d.annotate(str(z),(z,i+(j-.5)*.32),xytext=(3,0),textcoords='offset points',va='center',fontsize=6);source.append({'panel':'d','cohort':u+' / '+v,'measure':l,'value':z})
    d.set_yticks(range(3),[labels[u].replace('Synthetic ','S').replace('TCGA WES','TCGA').replace('MSK-IMPACT','MSK')+' /\n'+labels[v].replace('Synthetic ','S').replace('TCGA WES','TCGA').replace('MSK-IMPACT','MSK') for u,v in combo]);d.invert_yaxis();d.set_xlabel('Same-direction significant pairs');d.set_xlim(0,max(2,maxrep*1.24));d.xaxis.set_major_locator(MaxNLocator(integer=True));d.legend(handles=[Patch(facecolor=COLORS[0],label='Naive'),Patch(facecolor=COLORS[1],hatch='//',label='Joint')],loc='lower center',bbox_to_anchor=(.5,-.32),ncol=2)
    save(fig,'overview',out,synthetic)
    pd.DataFrame(source).to_csv(out/'overview_source.csv',index=False)
    common=set.intersection(*(set(df.loc[(df.study_id==s)&df.joint_significant,'pair']) for s in studies));common=sorted(p for p in common if len(set(np.sign(df.loc[df.pair==p,'joint_log2or'])))==1)
    if not common: return
    fig,axs=plt.subplots(1,len(common),figsize=(180/25.4,72/25.4),squeeze=False);fig.subplots_adjust(left=.16,right=.98,bottom=.26 if synthetic else .20,top=.82,wspace=.66)
    source=[]
    for a,p in zip(axs.flat,common):
        sub=df[df.pair==p].set_index('study_id');a.set_title(p.replace('::',' / '),loc='left')
        for i,k in enumerate(studies):
            r=sub.loc[k];a.plot([r.naive_log2or,r.joint_log2or],[i-.08,i+.08],color=COLORS[i]);a.scatter(r.naive_log2or,i-.08,s=22,marker=MARKERS[i],facecolor='white',edgecolor=COLORS[i],linewidth=.9,zorder=3);a.scatter(r.joint_log2or,i+.08,s=22,marker=MARKERS[i],color=COLORS[i],zorder=4);source.extend({'pair':p,'cohort':k,'layer':l,'log2or':r[l+'_log2or'],'q':r[l+'_q']} for l in ['naive','joint'])
        a.set_yticks(range(n),list(labels.values()));a.set_ylim(n-.45,-.55);a.axvline(0,color='#777',ls='--',lw=.7);a.set_xlabel('Reported log₂ odds ratio')
        a.legend(handles=[Line2D([],[],color='#555',marker='o',markerfacecolor='white',linestyle='none',label='Naive'),Line2D([],[],color='#555',marker='o',linestyle='none',label='Joint')],loc='upper center',bbox_to_anchor=(.5,1.24),ncol=2)
    save(fig,'replicated_pairs',out,synthetic);pd.DataFrame(source).to_csv(out/'replicated_pairs_source.csv',index=False)


def explorer(df,summary,out,synthetic):
    out.parent.mkdir(parents=True,exist_ok=True);labels=names(summary)
    fields=['study_id','pair','audit_category','coverage_fraction']+[l+'_'+x for l in LAYERS for x in ['p','q','log2or','bounded_or']]+['n_'+l for l in LAYERS]
    rows=[[None if pd.isna(v) else v.item() if hasattr(v,'item') else v for v in r] for r in df[fields].itertuples(index=False,name=None)]
    payload={'fields':fields,'rows':rows,'summary':summary,'layers':LAYERS,'labels':LABELS,'studies':labels,'synthetic':synthetic}
    fallback='<table><thead><tr><th scope="col">Cohort</th>'+''.join('<th scope="col">'+x+'</th>' for x in LABELS)+'</tr></thead><tbody>'+''.join('<tr><th scope="row">'+html.escape(v)+'</th>'+''.join('<td>'+str(summary['significant'][s][l])+'</td>' for l in LAYERS)+'</tr>' for s,v in labels.items())+'</tbody></table>'
    note=('This worked example uses independently simulated samples and fictional gene identifiers to illustrate software behaviour. It is not a breast cancer study.' if synthetic else 'The estimates use external processed cohort tables. Mutation burden is a panel-universe count; subtype adjustment uses patients with known subtype.')
    title='Worked example · simulated inputs' if synthetic else 'External cohort analysis'
    credit=('Software example using simulated inputs; no clinical data or biological findings. See the repository documentation for the statistical methods and data sources.' if synthetic else 'Data sources: cBioPortal DataHub; TCGA PanCancer Atlas breast carcinoma, METABRIC and MSK breast cancer. Consult the corresponding input provenance and study-specific licences.' if set(labels)==set(REAL_NAMES) else 'External processed data. Consult the corresponding input provenance and study-specific licences.')
    sample_count=sum(c['samples'] for c in summary['cohorts'].values())
    metrics=''.join('<div class="metric"><strong>'+format(v,',')+'</strong><span>'+html.escape(label)+'</span></div>' for v,label in [(len(labels),'Simulated cohorts' if synthetic else 'Cohorts'),(sample_count,'Simulated samples' if synthetic else 'Sequenced samples'),(len(df),'Cohort-specific gene pairs')])
    replacements={'PAYLOAD':json.dumps(payload,allow_nan=False,separators=(',',':')).replace('<','\\u003c'),'FALLBACK':fallback,'MODE':title,'NOTE':note,'CREDIT':credit,'METRICS':metrics,'OVERVIEW_TITLE':'Example dataset and results' if synthetic else 'Cohort composition and results'}
    tpl=(ROOT/'explorer_template.html').read_text(encoding='utf-8')
    for key,value in replacements.items(): tpl=tpl.replace('@@'+key+'@@',value)
    out.write_text(tpl,encoding='utf-8')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--results',type=Path,required=True);p.add_argument('--figures',type=Path,required=True);p.add_argument('--html',type=Path,required=True);a=p.parse_args()
    df=pd.read_csv(a.results/'pairs.csv');summary=json.loads((a.results/'summary.json').read_text());synthetic=all(k.startswith('synthetic_') for k in summary['cohorts']);figures(df,summary,a.figures,synthetic);explorer(df,summary,a.html,synthetic)

if __name__=='__main__':main()
