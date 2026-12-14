import argparse
from pathlib import Path
from .core import run

def main():
    p=argparse.ArgumentParser(description='Audit somatic mutation pair associations.'); sub=p.add_subparsers(dest='command',required=True)
    for name in ['run','demo']:
        q=sub.add_parser(name,help='Run the independently simulated fixture' if name=='demo' else 'Run external processed cohort tables');q.add_argument('--out',required=True,type=Path)
        if name=='run':q.add_argument('--data',required=True,type=Path)
    a=p.parse_args();
    if a.command=='demo': print('Synthetic demonstration: no clinical records or biological findings.',flush=True)
    root=a.data if a.command=='run' else Path(__file__).parent/'data'; run(root,a.out)
