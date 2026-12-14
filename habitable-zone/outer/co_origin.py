"""Stellar mass and temperature in the 2013 CORALIE sample from Mortier et al."""
from co_match import *
def run():
    f=C/'origin.csv'
    if f.exists():return
    fields='Star,Mass,Teff,Planet,_RA,_DE'
    q={'-source':'J/A+A/551/A112/table1','-out.max':'2000','-out':fields}
    m,b=get(BASE,q,40)
    if m.get('status')!=200:raise ValueError('catalog unavailable')
    text=[s for s in b.decode('utf8','replace').splitlines()if s.strip()and not s.startswith('#')]
    if text[0].split('\t')!=fields.split(','):raise ValueError('schema')
    start=next(k for k,z in enumerate(text)if re.fullmatch(r'[\s\-]+',z))
    z=[dict(zip(fields.split(','),[x.strip()for x in r.split('\t')]))for r in text[start+1:]]
    if not 1180<len(z)<1300:raise ValueError('size')
    write(f,z);jwrite(f.with_suffix('.json'),dict(m,extracted=dig(f)));print(len(z))
if __name__=='__main__':run()
