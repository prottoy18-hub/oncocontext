"""Create the independent synthetic input fixture from a fixed random seed."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import numpy as np
import pandas as pd


def generate(root):
    root=Path(root)
    if root.exists() and any(root.iterdir()): raise FileExistsError('Output directory must be new or empty')
    (root/'cohorts').mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(7621)
    genes=[f'SIM_{c}' for c in 'ABCDEFGH']
    panels={'SIM_FULL':genes,'SIM_SHORT':genes[:6]}
    definitions={k:[{'entrez_id':str(900001+genes.index(g)),'hugo_symbol':g} for g in v] for k,v in panels.items()}
    (root/'panel_definitions.json').write_text(json.dumps(definitions,indent=2)+'\n',encoding='utf-8')
    pairs=[]
    for ci in range(3):
        study=f'synthetic_{ci+1}'; samples=[]; mutations=[]
        for i in range(240):
            subtype='S1' if i%2==0 else 'S2'
            latent=rng.random()<(.67 if subtype=='S1' else .32)
            a=rng.random()<(.87 if latent else .12); b=rng.random()<(.83 if latent else .09)
            c=rng.random()<.42; d=rng.random()<(.09 if c else .65)
            x=[a,b,c,d,*list(rng.random(4)<(.35 if subtype=='S1' else .22))]
            panel='SIM_SHORT' if i%5==0 else 'SIM_FULL'; covered=panels[panel]
            count=sum(v for g,v in zip(genes,x) if g in covered)
            for j in range(2 if i%17==0 else 1):
                sid=f'SIM{ci+1}_{i:03d}_{j}'
                samples.append([sid,f'SIM{ci+1}_{i:03d}',panel,subtype if i%13 else 'Unknown',j,count])
                mutations.extend([sid,g,str(900001+genes.index(g))] for g,v in zip(genes,x) if v and g in covered)
        pd.DataFrame(samples,columns=['SAMPLE_ID','PATIENT_ID','PANEL_ID','SUBTYPE_HARM','is_primary_rank','TOTAL_MUT_GENES']).to_csv(root/'cohorts'/f'{study}_samples.csv',index=False,lineterminator='\n')
        pd.DataFrame(mutations,columns=['SAMPLE_ID','CANON_SYMBOL','CANON_ENTREZ']).to_csv(root/'cohorts'/f'{study}_driver_mutations.csv',index=False,lineterminator='\n')
        pairs.extend([study,a,b] for a,b in combinations(genes,2))
    pd.DataFrame(pairs,columns=['study_id','g1','g2']).to_csv(root/'pairs.csv',index=False,lineterminator='\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);generate(p.parse_args().out)
