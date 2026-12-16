from pathlib import Path
import os,time,json,signal,traceback
R=Path(__file__).resolve().parents[1];os.chdir(R);p=R/'qa/batch-count-smoke.json';start=time.time();record={'state':'running','scientific_study':False,'started':start}
def stop(*_):raise TimeoutError('600second batch count compatibility limit')
signal.signal(signal.SIGALRM,stop);signal.alarm(600)
try:
 import torch
 from boltz.run_untwisted import load_model,predict
 torch.set_num_threads(4);torch.mps.set_per_process_memory_fraction(.55)
 model=load_model(cache=R/'model-cache',sampling_steps=2,recycling_steps=1,write_full_pae=False,write_full_pde=False)
 model.predict_args['diffusion_samples']=4
 predict.callback(data='inputs/technical-smoke.yaml',out_dir='technical-batch-count',cache=str(R/'model-cache'),model_module=model,accelerator='mps',devices=1,sampling_steps=2,recycling_steps=1,num_workers=0,use_msa_server=False,write_full_pae=False,write_full_pde=False,seed=2026121607,diffusion_samples=4)
 files=list((R/'technical-batch-count').rglob('*.cif'));assert len(files)==4,len(files);record.update(state='complete',requested_samples=4,actual_coordinate_files=len(files))
except BaseException as e:record.update(state='failed',error=f'{type(e).__name__}: {e}');traceback.print_exc();raise
finally:record['ended']=time.time();p.write_text(json.dumps(record,indent=2)+'\n')
