"""Descriptions of instruments and columns. No time series or row calls."""
from yr_counts import *
from nv_schema import columns
def main():
    names=[q['path']for q in read(YR/'catalogs.csv')if q['rv']=='1' and (q['catalog'] in CATALOGS[:4] or q['path'].rsplit('/',1)[-1] in ('hd147379','table8','table6','table7','ltt3780r','toi1685r','toi521e','toi521i')or q['catalog']in ('J/AJ/160/3','J/A+A/666/A155'))]
    old={}
    for doc in ['north/schema.jsonl','quiet/schema.jsonl','pfs/schema.jsonl','xm/schema.jsonl']:
        if not Path(doc).exists():continue
        for t in map(json.loads,Path(doc).read_text().splitlines()):
            if t.get('fields'):old[t['path']]=dict(t,origin=doc)
    p=YR/'schema.jsonl'
    have={q['path']for q in map(json.loads,p.read_text().splitlines())}if p.exists()else set()
    for x in names:
        if x in have:continue
        if x in old:t=old[x]
        else:t=dict(columns(x),origin='direct')
        with p.open('a')as f:f.write(json.dumps(t,sort_keys=True)+'\n')
        print(x,[q['field']for q in t['fields']],flush=True)
        if t.get('status')==429:raise RuntimeError('cooldown')
        if x not in old:time.sleep(1.6)
if __name__=='__main__':
    if (YR/'time_lock.json').exists():raise ValueError('sealed')
    main()
