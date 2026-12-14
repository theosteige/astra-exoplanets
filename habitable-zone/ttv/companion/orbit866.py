"""Project just source ID and published period. No Gaia observation times, phase, flux, S/N or images."""
from aggregate866 import *
def run():
 region=f'{int(ID)>>59:X}'+''.join(str((int(ID)>>(59-2*n))&3)for n in range(1,13))
 prefix='Gaia/gdr4/Variability/VariPlanetaryTransit/data/'
 parent=inventory(prefix)
 assert parent['truncated']=='false'
 matches=[name for name in parent['dirs']if region.startswith(name.split('=')[-1].strip('/'))]
 assert len(matches)==1 and matches[0]==prefix+'region=3221/'
 sub=inventory(matches[0])
 assert len(sub['dirs'])==1 and sub['truncated']=='false'
 listing=inventory(sub['dirs'][0])
 assert not listing['dirs'] and listing['truncated']=='false'
 print('N file',len(listing['items']),flush=True)
 assert len(listing['items'])==1
 file,(n,tag)=next(iter(listing['items'].items()))
 assert 'VariPlanetaryTransit' in file and 0<n<1400000
 info=meta(file,n,tag,'period_table_schema')
 allowed=['source_id','transit_period']
 assert set(allowed)<=set(info['columns'])
 x=meta(file,n,tag,'period_identifier',allowed)
 # The initial hypothesis that every performance-list object had a period row was false.
 # Classify absence explicitly rather than infer any frequency or orbital constraint.
 assert x['nrows']==4 and not x['exact']
 print('No period row for this source in the published region, consistent with known-reference membership.')
if __name__=='__main__':run()
