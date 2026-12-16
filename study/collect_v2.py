"""One prospective collection; refuses to run without an exact freeze."""
from pathlib import Path
import os,json,hashlib,time,signal,traceback,subprocess,importlib.util
R=Path(__file__).resolve().parents[1];os.chdir(R)

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  while b:=f.read(8*1024**2):h.update(b)
 return h.hexdigest()

def collect():
 freeze=json.loads((R/'STUDY_FREEZE_V2.json').read_text())
 for name,digest in freeze['files'].items():
  assert sha(R/name)==digest,name
  if not name.startswith(('upstream/','model-cache/')):
   blob=subprocess.check_output(['git','show','HEAD:'+name],cwd=R);assert hashlib.sha256(blob).hexdigest()==digest,'Frozen Git blob differs: '+name
 assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=R/'upstream',text=True).strip()==freeze['upstream_commit']
 installed=Path(importlib.util.find_spec('boltz').origin).parent
 for record in json.loads((R/'qa/installed-source-check.json').read_text())['files']:
  assert sha(installed/record['file'])==record['sha256'],'Installed source changed: '+record['file']
 assert not (R/'attempt-2/results').exists(),'Never overwrite an earlier attempt'
 receipt_dir=R/'attempt-2/results';receipt_dir.mkdir();started=time.time();receipt={'state':'starting','started':started,'stages':[],'freeze_sha256':sha(R/'STUDY_FREEZE_V2.json')}
 status=receipt_dir/'collection.json'
 def save():status.write_text(json.dumps(receipt,indent=2)+'\n')
 save()
 def expired(*_):raise TimeoutError('Frozen stage/total collection wall-time limit')
 signal.signal(signal.SIGALRM,expired)
 try:
  import torch
  from boltz import run_untwisted,run_twisted
  torch.set_num_threads(4)
  device=freeze['device'];assert device=='mps'
  torch.mps.set_per_process_memory_fraction(.55)
  model=run_untwisted.load_model(cache=R/'model-cache',sampling_steps=200,recycling_steps=3,write_full_pae=False,write_full_pde=False)
  common=dict(cache=str(R/'model-cache'),model_module=model,accelerator=device,devices=1,sampling_steps=200,recycling_steps=3,num_workers=0,use_msa_server=False,write_full_pae=False,write_full_pde=False)
  for index,row in enumerate(json.loads((R/'inputs/selected-systems.json').read_text())):
   system=row['system_id'];ref=None
   stages=[('reference',2026121604+index,1)]
   for replicate in range(2):
    seed=2026121610+10*index+replicate;stages.extend([(f'default-{replicate}',seed,16),(f'guided-{replicate}',seed,4)])
   for kind,seed,n in stages:
    remaining=43200-(time.time()-started)
    if remaining<=0:raise TimeoutError('Frozen43200second total limit')
    signal.alarm(max(1,int(min(7200,remaining))))
    assert __import__('shutil').disk_usage(R).free>4*1024**3,'Keep4GiB free'
    out=receipt_dir/system/kind;assert not out.exists();before=time.time();stage={'system':system,'kind':kind,'seed':seed,'state':'running','started':before};receipt['stages'].append(stage);save()
    args=dict(common,data=f'inputs/{system}.yaml',seed=seed,out_dir=str(out),diffusion_samples=n)
    if kind.startswith('guided'):
     assert ref is not None
     run_twisted.predict.callback(input_cif=str(ref),twist_target_values=[0.,2.,4.,6.],twist_strength_values=15.,tstart_step='200',tstop_step='0',twist_rmsd_full_sequence=False,ess_threshold=1/3,**args)
    elif kind.startswith('default'):
     for chunk in range(4):
      batch_args=dict(args,out_dir=str(out/f'chunk-{chunk}'),diffusion_samples=4,seed=seed+1000*chunk)
      model.predict_args['diffusion_samples']=4
      run_untwisted.predict.callback(**batch_args)
    else:
     model.predict_args['diffusion_samples']=n
     run_untwisted.predict.callback(**args)
    files=sorted(out.rglob('*.cif'));expected=16 if kind.startswith(('guided','default')) else 1
    assert len(files)==expected,(system,kind,len(files),expected)
    if kind=='reference':ref=files[0]
    stage.update(state='complete',ended=time.time(),seconds=time.time()-before,files=[{'file':str(f.relative_to(R)),'sha256':sha(f)} for f in files]);save()
  receipt['state']='complete'
 except BaseException as e:
  receipt.update(state='failed',error=f'{type(e).__name__}: {e}');traceback.print_exc();raise
 finally:
  signal.alarm(0);receipt['ended']=time.time();save()
if __name__=='__main__':collect()
