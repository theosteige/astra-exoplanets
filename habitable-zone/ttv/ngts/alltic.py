from masttic import *
import concurrent.futures,time
def worker(v):
 for i in range(2):
  try:return cone(v)
  except Exception as e:print(v.source_id,'failed',str(e)[:100],flush=True)
 return []
def run():
 p=initial()[0]
 with concurrent.futures.ThreadPoolExecutor(2)as x:rows=[a for s in x.map(worker,p.itertuples())for a in s]
 output=pd.DataFrame(rows)
 print('TIC',len(output),output.source_id.nunique())
 output.to_csv(D/'tic_mast.csv',index=False)
if __name__=='__main__':run()
