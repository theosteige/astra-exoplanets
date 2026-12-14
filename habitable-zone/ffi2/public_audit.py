"""Check archived public replays against independent trial and source records, offline."""
from pathlib import Path
import csv,json,re
from collections import Counter

def read(path):return json.loads(Path(path).read_text())
def audit():
    ref=Counter()
    for rec in csv.DictReader(Path('tables/trials.csv').open()):
        g=rec['source_id'];tic=rec['tic']
        q=read(f'forecasts/{g}.json');b=read(f'reserve/{g}_result.json')
        for d in q['discovery']:
            ref['DISCOVERY',g,d['role'],str(d['sec']),d['sha256']]+=1
        for v in b['visits'].values():
            ref['PUBLIC',g,str(v['sec']),v['science_sha256']]+=1
        ref['DISCOVERY','REPRODUCED',rec['order'],g,tic,str(len(q['discovery']))]+=1
        ref['REPRODUCED',g,tic,'public','passed',str(b['stats']['passed'])]+=1
    got=Counter()
    for raw in Path('public_receipts.log').read_text().splitlines():
        words=tuple(raw.split())
        if not words or words[0]not in ('DISCOVERY','PUBLIC','REPRODUCED'):continue
        if words[:2]==('DISCOVERY','REPRODUCED'):words=words[:6]
        got[words]+=1
    assert got==ref, ('Missing or incorrect receipts', list((ref-got).keys())[:2],'Unexpected receipts',list((got-ref).keys())[:2])
    print('VERIFIED',sum(k[0]=='REPRODUCED' for k in got),'trial replays with',sum(k[0]=='DISCOVERY'and k[1]!='REPRODUCED'for k in got),'discovery products and',sum(k[0]=='PUBLIC'for k in got),'later cutouts')
if __name__=='__main__':audit()
