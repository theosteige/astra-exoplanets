"""Late static field protection received after the date-only lock."""
from dt_static import *
from sp_positions import vec
def run():
    p=Path('../ttv/remnant/proposal.csv');expected='e1d6f2947cae8edfd59bcf800b582901ef30f992b037009a60232f8ce575691c'
    assert dig(p)==expected;n=read(p);assert len(n)==12
    rows=[]
    for star in read(U/'stars.csv'):
        for z in n:
            delta=min(dist(pos(star,y),vec(num(z['ra']),num(z['dec'])))for y in [1991.,2000.,2016.,2027.])
            if delta<=400.:raise ValueError('KIC overlap')
            rows.append(dict(star=star['hostname'],kic=z['KIC'],delta=round(delta,4),input=expected))
    f=U/'remnant.csv'
    if not f.exists():write(f,rows)
    print(len(rows),min(z['delta']for z in rows))
if __name__=='__main__':run()
