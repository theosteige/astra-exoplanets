"""Retain the original URL parameter order after the JSON serializer sorted key names."""
from uv_finish_dates import *
from uv_masks import ADD_HASH
import urllib.parse,requests
def ordered():
    canonical=allow2(ADD_HASH);a=wanted()
    if canonical!=a:raise ValueError('selectors')
    rows=[]
    for u,b in zip(canonical,a):
        k=u['request']['id'];first=raw(UET/(k+'.json'))['url']
        v,w=[requests.Request('GET',BASE,params=q['request']['params']).prepare().url for q in (u,b)]
        if w!=first or urllib.parse.parse_qs(v.split('?')[1])!=urllib.parse.parse_qs(w.split('?')[1]):raise ValueError('selectors')
        rows.append(dict(id=k,registered=first,sorted=v,exact=w,remaining=1 if k=='u00'else 2))
    return rows
def receipt():
    note=UV/'ordering.json'
    if note.exists():raise FileExistsError
    jwrite(note,dict(time=CODE,index=IDX,addendum=ADD_HASH,utc=now(),adapter=dig(Path(__file__)),reason='One u00 date request serialized the registered keys in alphabetical rather than original order. Source, column list, label and maximum identical. Existing string comparison stopped before parsing. No bytes retained from that response. No u03 request in that invocation. This adapter preserves the first URL exactly and counts the earlier attempt against the limit.',items=ordered()))
    print(dig(note),dig(Path(__file__)))
def execute(h):
    note=UV/'ordering.json'
    if dig(note)!=h or raw(note)['items']!=ordered()or raw(note)['adapter']!=dig(Path(__file__)):raise ValueError('adapter')
    for u,item in zip(wanted(),ordered()):
        z=u['request'];k=z['id'];dest=UET/(k+'.csv')
        for i in range(2-item['remaining'],2):
            r=UET/(k+'_repeat'+str(i)+'.json')
            if dest.exists()or r.exists():raise FileExistsError
            info,b=get(item['exact'],None,100)
            if info['url']!=item['registered']:raise ValueError('URL')
            info.update(lock=CODE,addendum=ADD_HASH,order=h,id=k,header=[s[:170]for s in b.decode(errors='replace').splitlines()if s.startswith(('#Column','#ERROR','#INFO','#Warning','#!'))])
            try:
                if info.get('status')!=200:raise ValueError('request')
                a=uvdates(z,b)
                if len(a)!=u['expected']:raise ValueError('count')
                write(dest,a);info.update(rows=len(a),sha_output=dig(dest))
            except Exception as e:
                info.update(failure=str(e)if type(e)is ValueError and len(str(e))<=25 else type(e).__name__)
            jwrite(r,info)
            print(k,i,info.get('status'),info.get('rows'),info.get('failure'),info['header'][-2:],flush=True)
            if info.get('status')==429 or info.get('failure')=='unapproved label' or any('RV' in s for s in info['header']if s.startswith('#Column')):return
            if info.get('rows'):break
            if i==0:time.sleep(6.)
        time.sleep(2.)
if __name__=='__main__':
    if sys.argv[1]=='receipt':receipt()
    else:execute(sys.argv[1])
