"""Test availability using only the public search metadata widget, not a file or Lev2 listing."""
from kp_cal_2 import *
from kp_screen import obs
CAL2='98d3624d12e02749d8d42f97f70cd2a49bc413aab41f2002c3baa87ea0f0162c'
def targets():
    present(CAL2)
    idx=[]
    for r in authorized(META)[1:]:
        a,t,ok,g,n,w=obs(r)
        selected=listings(r,a)
        if len(selected)!=3:raise ValueError('coverage')
        for j in (2,1,0):
            x=selected[j]
            if not ok[a.index(x)]:raise ValueError('dated selector')
            idx.append(dict(id=r['id'],rank=j,koaid=x['koaid']))
    assert len(idx)==len(set(v['koaid']for v in idx))==18
    return sorted(idx,key=lambda x:(-x['rank'],x['id']))
def authorized_rows(code):
    f=P/'coverage_lock.json'
    if dig(f)!=code:raise ValueError('unregistered')
    z=json.loads(f.read_bytes())
    for k,v in z['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(Path.cwd())or dig(p)!=v:raise ValueError('dependency')
    entries=targets()
    if entries!=z['rows']:raise ValueError('coverage roster')
    return entries
def lock():
    f=P/'coverage_lock.json';assert not f.exists()
    base=P/'calibration_2_lock.json'
    files={Path(k)for k in json.loads(base.read_bytes())['files']}|{base,Path('kp_coverage.py'),Path('kp_screen.py')}
    files.update(P/x for x in ['calibration_2.json','distance.csv','prospects.csv','phase.csv.gz','proposals.csv.gz'])
    jwrite(f,dict(utc=now(),files={str(p):dig(p)for p in sorted(files)},rows=targets(),role='Only anonymous KOA exact-ID form metadata and its one-row IceTable search result per signed exposure, first/middle/last eligible night for each science direction. Do not follow any link, open a preview, package or retrieve any file, line list, measurement, spectrum or velocity. Trial split proposals are metadata-only.'))
    print(dig(f),len(files),len(authorized_rows(dig(f))))
def run(code):
    out=P/'coverage';rows=authorized_rows(code);out.mkdir(exist_ok=True)
    for r in rows:
        key=r['id'];k=r['koaid'];dst=out/(key+'_'+str(r['rank'])+'.json')
        if dst.exists():d=json.loads(dst.read_bytes())
        else:
            d=dict(utc=now(),koaid=k)
            try:
                with requests.Session()as s:d,b=view_row(s,k)
                if b is not None:
                    d['summary']=parse_table(b,k)
                    z=d['summary']
                    if z['matched']!=[k]:raise ValueError('metadata identity')
                    d['lev2']=int('lev2'in z['flags']and any(REDUCED in a['routes']and a['exact']for y in z['controls']for a in y['links']))
            except requests.RequestException as e:d.update(error=type(e).__name__)
            except ET.ParseError:d.update(error='search table format')
            except ValueError as e:d.update(error=str(e)if re.fullmatch('[A-Za-z0-9 -]{1,40}',str(e))else 'ValueError')
            d.update(coverage_lock=code);jwrite(dst,d)
            time.sleep(1.5)
        print(key,r['rank'],d.get('table_status'),d.get('lev2'),d.get('error'),flush=True)
        if d.get('koaid')!=k or d.get('table_status')!=200 or 'lev2'not in d:break
if __name__=='__main__':
    import sys
    if sys.argv[1]=='lock':lock()
    else:run(sys.argv[1])
