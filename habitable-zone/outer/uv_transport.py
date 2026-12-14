"""Same locked UVES timing requests, extended timeout and nonmeasurement diagnostics."""
from uv_time import *
from uv_join import CODE
def transport():
    d=allow(CODE);expected=['u00','u01']
    if (UV/'allocation.json').exists():raise FileExistsError
    if [raw(UET/(k+'.json')).get('failure')for k in expected]!=['request','schema']:raise ValueError('transport')
    for req in d['requests']:
        key=req['id'];rec=UET/(key+('_retry'if key in expected else '')+'.json');out=UET/(key+'.csv')
        if rec.exists()or out.exists():continue
        info,b=get(d['url'],req['params'],95)
        info.update(lock=CODE,transport=dig(Path(__file__)),id=key,first=dig(UET/(key+'.json'))if key in expected else '')
        if key in expected and info['url']!=raw(UET/(key+'.json'))['url']:raise ValueError('selector drift')
        lines=b.decode('utf-8',errors='replace').splitlines();rows=[s for s in lines if s.strip()and not s.startswith('#')]
        info['schema']=[s.split('\t')[0][:100]for s in lines if s.startswith(('#Column','#ERROR','#INFO','#!','#Warning'))]
        info['nlines']=len(rows)
        if rows and re.fullmatch(r'[\w\s_,-]+',rows[0])and not re.search('[0-9]',rows[0]):info['header']=rows[0][:60]
        try:
            if info.get('status')!=200:raise ValueError('request')
            data=uvdates(req,b)
            if data:
                write(out,data);info.update(rows=len(data),sha_output=dig(out))
            else:info.update(rows=0,reason='no rows for exact label')
        except Exception as e:
            info.update(failure=str(e)if type(e)is ValueError and len(str(e))<=25 else type(e).__name__)
        jwrite(rec,info)
        print(key,info.get('status'),info.get('rows'),info.get('failure'),info['nlines'],info.get('header'),info['schema'][-5:],flush=True)
        if info.get('status')==429 or info.get('failure')=='unapproved label':break
        time.sleep(2.)
if __name__=='__main__':transport()
