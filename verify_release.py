"""Check release integrity and compare a fresh run with a frozen reference."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import pandas as pd

ROOT=Path(__file__).resolve().parent
LAYERS=['naive','dedup','masked','burden','cmh','joint']

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def manifest_check():
    manifest=ROOT/'SHA256SUMS.txt'
    entries={}
    for line in manifest.read_text(encoding='utf-8').splitlines():
        digest,name=line.split('  ',1)
        if name in entries or Path(name).is_absolute() or '..' in Path(name).parts: raise ValueError('Invalid manifest path')
        entries[name]=digest
    for name,digest in entries.items():
        if sha(ROOT/name)!=digest: raise ValueError(f'Manifest mismatch: {name}')
    return entries

def compare(actual,frozen):
    pd.testing.assert_frame_equal(pd.read_csv(actual/'pairs.csv'),pd.read_csv(frozen/'pairs.csv'),check_dtype=False,rtol=5e-3,atol=2e-4)
    pd.testing.assert_frame_equal(pd.read_csv(actual/'replication.csv'),pd.read_csv(frozen/'replication.csv'))
    if json.loads((actual/'summary.json').read_text())!=json.loads((frozen/'summary.json').read_text()): raise ValueError('Summary differs')

def payload_check(page,frozen,summary,synthetic):
    payload=json.loads(re.search(r'<script type="application/json" id="payload">(.*?)</script>',page.read_text(encoding='utf-8'),re.S).group(1))
    pd.testing.assert_frame_equal(pd.DataFrame(payload['rows'],columns=payload['fields']),frozen[payload['fields']],check_dtype=False,rtol=1e-12,atol=1e-12)
    if payload['summary']!=summary or payload['synthetic'] is not synthetic:
        raise ValueError('Explorer dataset metadata differs')
    for study,group in frozen.groupby('study_id'):
        for layer in LAYERS:
            if int((group[layer+'_q']<=.05).sum())!=summary['significant'][study][layer]:
                raise ValueError('Explorer significance count differs')
    from html.parser import HTMLParser
    class Inventory(HTMLParser):
        def __init__(self):
            super().__init__(); self.ids=[]
        def handle_starttag(self,tag,attrs):
            for k,v in attrs:
                if k=='id': self.ids.append(v)
    parser=Inventory(); parser.feed(page.read_text(encoding='utf-8'))
    required={'composition','counts','metrics','cohort','layer','search','sig','detail','export','summary-details','methods'}
    if not required.issubset(parser.ids) or len(parser.ids)!=len(set(parser.ids)):
        raise ValueError('Explorer structure differs')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--results',type=Path);p.add_argument('--data',type=Path);p.add_argument('--reference',type=Path);p.add_argument('--html',type=Path,help='Verify a locally rendered explorer against its result tables');a=p.parse_args()
    manifest_check()
    frozen=pd.read_csv(ROOT/'results/pairs.csv')
    assert len(frozen)==84 and set(frozen.study_id)=={'synthetic_1','synthetic_2','synthetic_3'} and not frozen.duplicated(['study_id','pair']).any()
    for l in LAYERS:
        for col in ['p','q']: assert frozen[l+'_'+col].dropna().between(0,1).all()
        assert frozen[l+'_log2or'].dropna().between(-8,8).all()
        assert (frozen[l+'_significant']==(frozen[l+'_q']<=.05)).all()
    payload_check(ROOT/'docs/index.html',frozen,json.loads((ROOT/'results/summary.json').read_text(encoding='utf-8')),True)
    if a.data or a.reference:
        if not all([a.data,a.reference,a.results]):p.error('External verification requires --data, --reference and --results')
        provenance=json.loads((ROOT/'data/provenance.json').read_text())
        for name,digest in provenance['processed_input_sha256'].items():
            if sha(a.data/name)!=digest: raise ValueError(f'External input differs: {name}')
        compare(a.results,a.reference)
        print('PASS: external processed-input fingerprints and reference comparison')
    elif a.results: compare(a.results,ROOT/'results')
    if a.html:
        result_dir=a.results or ROOT/'results'
        result_summary=json.loads((result_dir/'summary.json').read_text(encoding='utf-8'))
        payload_check(a.html,pd.read_csv(result_dir/'pairs.csv'),result_summary,all(k.startswith('synthetic_') for k in result_summary['cohorts']))
        print('PASS: rendered explorer data and structure')
    print('PASS: manifest, synthetic result integrity and explorer payload'+(', fresh-run comparison' if a.results else ''))

if __name__=='__main__': main()
