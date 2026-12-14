"""Static host parameters, sample counts, published prior periods, aggregate HZ detection limits."""
from hw_columns import *
FIELDS={
   'table3':'HD OName1 OName2 Teff Inst nRV nSAI Ref SimbadName _RA _DE',
   'table9':'HD Teff aIHZ PerIHZ MpIHZ E_MpIHZ KIHZ aMHZ PerMHZ MpMHZ E_MpMHZ KMHZ aOHZ PerOHZ MpOHZ E_MpOHZ KOHZ',
   'table6':'HD Signal Per e_Per E_Per Class BibCode',
   'table7':'HD',
   'inst':'Acronym Instrument Observatory Telescope Size Ref'}
COUNTS=dict(table3=141,table9=120,table6=109,table7=74,inst=28)
def collect():
    p=HW/'tables_meta.json'
    if p.exists()or(HW/'time_lock.json').exists():raise ValueError('locked')
    logs=[];definitions=read(HW/'columns.csv')
    for k,which in FIELDS.items():
        expected=which.split()
        if k=='table5'or not set(expected)<={r['key']for r in definitions if r['table']==k}:raise ValueError('table')
        args={'-source':BASE+k,'-out':','.join(expected),'-out.max':COUNTS[k]+10,'-oc.form':'d','-out.form':'TSV'}
        m,b=get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',args,55);logs.append(m)
        ls=[r for r in b.decode('utf-8','replace').splitlines()if r and not r.startswith('#')]
        if m.get('status')==200 and ls:
            headers=ls[0].split('\t')
            if headers!=expected:
                print(k,headers,flush=True);continue
            skip=next(i for i in [1,2]if set(''.join(ls[i].split('\t')))<={'-'})
            rows=[]
            for text in ls[skip+1:]:
                x=text.split('\t')
                if len(x)!=len(expected):raise ValueError('shape')
                rows.append({col:t.strip() for col,t in zip(expected,x)})
            if len(rows)!=COUNTS[k]:raise ValueError('tally')
            dest=HW/(k+'.csv')
            if dest.exists():
                if read(dest)!=rows:raise ValueError('static mismatch')
            else:write(dest,rows)
            print(k,len(rows),flush=True);m.update(count=len(rows),columns=headers)
        else:print(k,m.get('status',m.get('error')),len(ls),flush=True)
        if m.get('status') in (403,429):break
        time.sleep(.75)
    jwrite(p,logs)
if __name__=='__main__':collect()
