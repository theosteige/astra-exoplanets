"""Transport-only fix after LCO count=1 (estimated) and 100 first-page records.
Keep the same forecast, direction, image level and type. No frame URLs followed.
"""
import epic211_praesepe as p
import hashlib,sys,json
def get():
    h=p.verify()
    assert h=='c8bf634ee931849190570cf42536ddc224cca4e99b35714d0f2cb0c03d5b2e31'
    dest=p.D/'LCO.json'
    if dest.exists():
        assert json.loads(dest.read_bytes())['parent']==h
        return
    records=[];pages=[];seen=set()
    query={'covers':f'POINT({p.POINT[0]} {p.POINT[1]})','OBSTYPE':'EXPOSE','public':'true','RLEVEL':91}
    for off in range(0,3000,100):
        r=p.requests.get(p.Q_LCO,params=dict(query,limit=100,offset=off),timeout=60,allow_redirects=False)
        assert r.status_code==200
        b=r.json();rows=b['results']
        pages.append(dict(offset=off,n=len(rows),count=b['count'],estimated=b.get('count_estimated'),
            has_next=bool(b.get('next')),utc=p.now(),sha=hashlib.sha256(r.content).hexdigest()))
        assert len(rows)<=100
        for row in rows:
            assert row['RLEVEL']==91 and row['id']not in seen
            seen.add(row['id'])
            if row['OBJECT']=='auto_focus':continue
            x={k:row[k] for k in ('id','basename','DATE_OBS','SITEID','INSTRUME','TELID','FILTER','EXPTIME','RLEVEL','PROPID','OBJECT')}
            assert 0<float(x['EXPTIME'])<2000
            records.append(x)
        print(off,len(rows),len(records),flush=True)
        if not rows:break
        p.time.sleep(1.2)
    assert len(rows)==0 and len(seen)>0
    p.put(dest,p.emit(dict(parent=h,url=p.Q_LCO,query=query,pages=pages,records=records,
          transport=p.sha(p.Path(__file__).resolve()),method='explicit offset until empty page, ignore estimated count')))
if __name__=='__main__':
    assert __debug__
    get()
    p.assess()
