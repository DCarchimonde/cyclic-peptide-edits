from fetch import *
def run():
 t='CHEMBL612558'
 def page2(offset):
  obj=get('activity.json?target_chembl_id='+t+'&standard_type=Papp&limit=1000&offset='+str(offset),'cell'+str(offset))
  print(obj['page_meta'],flush=True)
  return obj['page_meta']['total_count']
 n=page2(0)
 assert n==12389
 with ThreadPoolExecutor(max_workers=2) as p:
  for x in p.map(page2,range(1000,n,1000)):assert x==n
if __name__=='__main__':run()
