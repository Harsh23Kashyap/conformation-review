"""Acquire public benchmark MSAs without invoking a structure model."""
from pathlib import Path
import csv,hashlib,json,signal,tarfile,time,traceback
from boltz.data.msa.mmseqs2 import run_mmseqs2
R=Path(__file__).resolve().parents[1]
def stop(*_):raise TimeoutError('Prospective1200second acquisition limit')
signal.signal(signal.SIGALRM,stop);signal.alarm(1200)
# Restrict extraction of the remote data archive; no change to MSA computations.
original=tarfile.TarFile.extractall
def safe_extract(self,path='.',members=None,**kwargs):return original(self,path=path,members=members,filter='data')
tarfile.TarFile.extractall=safe_extract
rows=list(csv.DictReader((R/'upstream/datasets/domainmotion_sequences.csv').open()));selected=sorted(rows,key=lambda x:(len(x['sequence']),x['system_id']))[:3]
receipt={'selected_by':'three shortest released domain-motion sequences, ties system_id','source_commit':'d0fd34cb2e967e1ec5cd826afe2ad38d9fe33e05','external_destination':'https://api.colabfold.com','transmitted':'public released protein sequences only','model_inference':False,'started':time.time(),'state':'running','selected':[{'system_id':x['system_id'],'length':len(x['sequence'])} for x in selected]}
(R/'qa/msa-acquisition.json').write_text(json.dumps(receipt,indent=2)+'\n')
try:
 result=run_mmseqs2([x['sequence'] for x in selected],str(R/'inputs/msa-query'),use_env=True,use_pairing=False)
 receipt['files']=[]
 for row,msa in zip(selected,result,strict=True):
  p=R/'inputs'/f"{row['system_id']}.a3m";p.write_text(msa);receipt['files'].append({'file':str(p.relative_to(R)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size})
 receipt['state']='complete'
except BaseException as e:
 receipt.update(state='failed',error=f'{type(e).__name__}: {e}');traceback.print_exc();raise
finally:
 receipt['ended']=time.time();(R/'qa/msa-acquisition.json').write_text(json.dumps(receipt,indent=2)+'\n')
