from phngts import *
base='https://content.cld.iop.org/journals/1538-3881/167/5/238/revision1/'
def run():
 urls={'io1':base+'ajad32c8t1_mrt.txt','io01':base+'ajad32c8t01_mrt.txt','cds':'https://cdsarc.cds.unistra.fr/ftp/J/AJ/167/238/ReadMe','cds2':'https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/AJ/167/238?format=html','astropy':'https://data.aasjournals.org/journals/aj/167/238/ajad32c8t1_mrt.txt'}
 for n,u in urls.items():
  try:
   b=get('ph_'+n,u);print(n,len(b),b[:100],flush=True)
   if len(b)>500 and not b.startswith(b'<')and b'Title:'in b[:500]:break
  except Exception as e:print(n,str(e)[:90],flush=True)
if __name__=='__main__':run()
