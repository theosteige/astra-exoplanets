"""Get JWST TSO visit metadata through MAST, no access to observation data."""
from ir_check import *
import gzip,time
from collections import Counter
fields='filename,program,visit_id,detector,targname,targprop,targ_ra,targ_dec,expstart,expend,effexptm,productLevel,publicReleaseDate_mjd,exp_type,tsovisit,fileSize'
def get(inst):
    p=I/f'jwst_{inst}.json.gz'
    if p.exists():return json.loads(gzip.decompress(p.read_bytes()))['data']
    records=[];receipts=[];page=1;n=5000
    while True:
        payload=dict(service='Mast.Jwst.Filtered.'+inst,params=dict(columns=fields,filters=[dict(paramName='tsovisit',values=['T'])]),format='json',page=page,pagesize=n)
        for j in range(3):
            try:a,m,b=mast(payload);break
            except Exception as exc:
                if j==2:raise
                print(inst,page,type(exc).__name__,str(exc)[:130],flush=True);time.sleep(2.+j*4)
        print(inst,page,b,flush=True)
        if not a or any('tsovisit'not in r or str(r['tsovisit']).lower() not in ('true','t','1') for r in a):raise ValueError((inst,'unexpected TSO tag',a[:1]))
        receipts.append(dict(meta=m,paging=b))
        records.extend(a)
        if page==b['pagesFiltered']:break
        page+=1
    if len(records)!=b['rowsFiltered']or len({r['filename']for r in records})!=len(records):raise ValueError((inst,'missing or duplicated products'))
    data=dict(inst=inst,receipts=receipts,data=records)
    p.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),compresslevel=6,mtime=0))
    return records
def run():
    for inst in ('Nirspec','Niriss','Nircam','Miri'):
        try:
            a=get(inst)
            print(inst,len(a),len(set(r['visit_id'] for r in a)),Counter((r['productLevel'],r['exp_type'])for r in a).most_common(6),flush=True)
        except Exception as ex:print(inst,type(ex).__name__,str(ex)[:320],flush=True)
if __name__=='__main__':run()
