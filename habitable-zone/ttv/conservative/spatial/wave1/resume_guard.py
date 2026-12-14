"""Supplementary stricter disk floor, with signed request list and code unchanged."""
import mask_run as m,shutil,sys
sys.argv=['mask_run.py','rest']
call=m.Paced.get
def higher_free(*args,**kw):
 assert __debug__ and shutil.disk_usage(m.D).free>10.5*2**30
 return call(*args,**kw)
m.Paced.get=higher_free
m.main()
