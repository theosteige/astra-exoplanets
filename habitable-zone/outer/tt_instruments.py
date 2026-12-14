"""Record instrument, instrument-category keywords and aggregate counts only."""
from tt_fop1754 import *
def run():
    meta,d=fetch();assert meta['sha256']==meta['first_sha256']
    terms=['CARMENES','SPIRou','HARPS-N','HARPS','HPF','NEID','KPF','NIRPS','ESPRESSO','HIRES','MAROON-X','PFS','SOPHIE','APF','TRES','CHIRON','FIES','IRD','CORALIE','ELODIE','radial velocity','RV','SG2','SG4','LCO','LCOGT','MuSCAT','TRAPPIST','SPECULOOS','SAINT-EX','MEarth','CHEOPS','Kepler','HST','JWST','Spitzer','ULMT','McDonald','TMMT','ExTrA','Gaia','NESSI','Keck','WIYN']
    sections={};typespec={'imaging':['itel','iinst','ifilt'],'spectroscopy':['stel','sinst','ssres'],'time_series':['tstel','tscam','tsfilt','tstype'],'files':['ftype','fext']}
    for k,v in typespec.items():
        cnt=Counter('|'.join(str(x.get(f)or'')for f in v)for x in d[k]);keywords=Counter()
        for x in d[k]:
            txt=' '.join(str(x.get(f)or'')for f in ['fname','fdesc','ftag','ftype','snotes','stag','sinst','stel','tsnotes','tstag','tstel','tscam','inotes','itel','iinst'])
            txt=txt.replace('_',' ')
            for s in terms:
                if re.search(r'(?<![a-zA-Z])'+re.escape(s)+r'(?![a-zA-Z])',txt,re.I):keywords[s]+=1
        sections[k]=dict(labels=v,count=len(d[k]),types=cnt,keywords=keywords)
        print(k,dict(cnt)if k!='files'else cnt.most_common(15),dict(keywords))
    (META/'instruments.json').write_text(json.dumps(dict(**meta,aggregate=sections),sort_keys=True,indent=2)+'\n')
if __name__=='__main__':run()
