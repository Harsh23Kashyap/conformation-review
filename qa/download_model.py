from pathlib import Path
import json,urllib.request,hashlib,os,shutil,time
r=Path(__file__).resolve().parents[1];api=json.loads((r/'sources/model-api.json').read_text());cache=r/'model-cache';cache.mkdir(exist_ok=True);records=[]
for name in ['ccd.pkl','boltz1_conf.ckpt']:
 item=next(x for x in api['siblings'] if x['rfilename']==name);expected=item['lfs']['sha256'];target=cache/name
 if not target.exists():
  assert shutil.disk_usage(cache).free>item['size']+6*1024**3,'Keep6GiB free'
  tmp=cache/(name+'.partial');url=f"https://huggingface.co/boltz-community/boltz-1/resolve/{api['sha']}/{name}"
  h=hashlib.sha256();n=0
  with urllib.request.urlopen(url,timeout=90) as response,tmp.open('xb') as f:
   while b:=response.read(8*1024**2):f.write(b);h.update(b);n+=len(b)
  assert n==item['size'] and h.hexdigest()==expected,(name,n,h.hexdigest());os.replace(tmp,target)
 else:
  h=hashlib.sha256();n=0
  with target.open('rb') as f:
   while b:=f.read(8*1024**2):h.update(b);n+=len(b)
  assert n==item['size'] and h.hexdigest()==expected
 records.append({'file':name,'revision':api['sha'],'bytes':n,'sha256':expected});print(name,n,'verified',flush=True)
 (r/'qa/model-download.json').write_text(json.dumps(records,indent=2)+'\n')
