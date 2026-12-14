from public import *
m.P=D/'literature/47955907'
u='https://gea.esac.esa.int/tap-server/tap/sync'
q='SELECT TOP 1 * FROM gaiadr4.vari_rotation_modulation WHERE source_id=6217718571250163840'
b=m.fetch('rotation_host.csv',u,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),cap=80000)
if b:
 x=list(csv.DictReader(b.decode().splitlines()))
 if x:print({k:v for k,v in x[0].items()if 'period'in k or 'freq'in k})
