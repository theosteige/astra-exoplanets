"""Static VizieR survey definitions. No request for individual table rows."""
from hx_match import *
from nv_schema import columns as vizcolumns
from nv_viz import table_rows
T19='J/MNRAS/484/L8'
def forms():
    check();p=HXR/'form_t19.json'
    if not p.exists():
        d,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-2',{'-source':T19},30)
        if d.get('status')!=200:raise ValueError(d.get('status'))
        tables=table_rows(b);jwrite(p,dict(d,tables=tables))
    print(raw(p)['tables'])
    for t in raw(p)['tables']:
        src=t['path']
        if not src.startswith(T19+'/'):continue
        f=HXR/('form_t19_'+src.split('/')[-1]+'.json')
        if not f.exists():
            time.sleep(1.5);result=vizcolumns(src)
            if result.get('status')!=200:raise ValueError(result.get('status'))
            jwrite(f,result)
        print(src,[x['field']for x in raw(f)['fields']])
if __name__=='__main__':forms()
