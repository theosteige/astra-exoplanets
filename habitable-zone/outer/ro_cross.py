"""Exposure-level guard for the two new directions. Calendar labels only."""
from ro_dates import *
from gp_calendar import cross
TLOCK='03c3c557d4d5a96cc35b50443f65750a3299fee0b789c7d3e428c4cd8d70da8a'
GG=Path('harpn649');GP=Path('gaps');CAL=RO/'timing'
def safeguards():
    bits=json.loads((GG/'allocation.json').read_bytes())['files']
    if dig(GG/'late.json')!=bits['harpn649/late.json']:raise ValueError('GG timing origin')
    prev=json.loads((GG/'late.json').read_bytes())['other_HN'];res={}
    for x in prev:
        key=x['key'];opt=key=='target_catname';t='obs_start_mjd'if opt else'BJD'
        path=GG/('repair/valid.csv.gz'if opt else'dates/guard_D.csv.gz')
        m=2400000.5 if opt else 2400000.
        rows=read(path);res['C2'if opt else'HADES']=np.array([num(r[t])+m for r in rows if num(r[t])>=num(x['limits'][r[key]])])
        res['allC2'if opt else'allHADES']=np.array([num(r[t])+m for r in rows])
    res['missing']=np.array([num(r['jd_noon'])for r in read(GG/'repair/exclusions.csv')])
    res['other']=np.array(cross()['HN'])
    g=read(GG/'calendar/hn.csv');p=[x for x in read(GP/'calendar/records.csv.gz')if x['src']=='GAPS']
    res['GGr']=np.array([num(r['t'])for r in g if r['role']=='R'])
    res['GPr']=np.array([num(r['jd'])for r in p if r['role']=='R'])
    res['GGall']=np.array([num(r['t'])for r in g])
    res['GPall']=np.array([num(r['jd'])for r in p])
    names=['C2','HADES','missing','other','GGr','GPr','GGall','GPall']
    if [len(res[k])for k in names]!=[1656,1708,16,181,57,45,147,94]:raise ValueError('masks')
    return res
def nearest(t,group):return float(np.min(abs(np.asarray(group)-t)))if len(group)else 1.e7
def compare(t,guards):
    values={k:nearest(t,v)for k,v in guards.items()}
    mild=all(values[x]>(2.1 if x=='missing'else 1.02)for x in ['C2','HADES','missing','other','GGr','GPr'])
    severe=all(values[x]>(2.1 if x=='missing'else 1.02)for x in values)
    return dict(**values,unshared_R=int(mild),unshared=int(severe))
if __name__=='__main__':print({k:len(v)for k,v in safeguards().items()})
