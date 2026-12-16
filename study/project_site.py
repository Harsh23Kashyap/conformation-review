"""Project saved evidence and rigidly aligned C-alpha traces for the review desk."""
from pathlib import Path
import json,re,shutil
import numpy as np
R=Path(__file__).resolve().parents[1]
records=json.loads((R/'attempt-2/analysis/candidates.json').read_text());cohorts=json.loads((R/'attempt-2/analysis/cohorts.json').read_text());secondary=json.loads((R/'attempt-2/analysis/secondary-evidence.json').read_text())
mapping={x['system_id']:x for x in json.loads((R/'inputs/reference-mapping.json').read_text())['systems']};index={r['id']:i for i,r in enumerate(records)}
visual=[];references={}
def align(a,b):
 x=a-a.mean(0);y=b-b.mean(0);u,_,v=np.linalg.svd(x.T@y);d=np.ones(3);d[-1]=np.linalg.det(u@v);return (x@(u*d)@v)
for name,m in mapping.items():
 pos=m['shared_exact_residue_positions'];refs=[np.array([r['target_position_map'][str(i)]['ca'] for i in pos],dtype=float) for r in m['references']]
 _,_,v=np.linalg.svd(refs[0]-refs[0].mean(0),full_matrices=False);frame=v.T
 if np.linalg.det(frame)<0:frame[:,-1]*=-1
 refs_visual=[(refs[0]-refs[0].mean(0))@frame,align(refs[1],refs[0])@frame]
 references[name]={'positions':pos,'coordinates':[x.tolist() for x in refs_visual],'reference_metadata':[{k:v for k,v in r.items() if k!='target_position_map'} for r in m['references']]}
 for r in records:
  if r['system']!=name:continue
  raw=np.array(r['ca'])[pos];coords=align(raw,refs[0])@frame
  assert np.allclose(np.linalg.norm(np.diff(coords,axis=0),axis=1),np.linalg.norm(np.diff(raw,axis=0),axis=1))
  center=re.search(r'beta_([\d.]+)',r['id']);chunk=re.search(r'chunk-(\d+)',r['id']);sample=int(re.search(r'model_(\d+)\.cif',r['id'])[1])
  visual.append({'index':index[r['id']],'id':r['id'],'system':name,'replicate':r['replicate'],'pool':r['pool'],'label':f'{center[1]} Å · {sample+1}' if center else f'Batch {int(chunk[1])+1} · {sample+1}','confidence':r['confidence'],'mean_plddt':r['mean_plddt'],'physical_pass':r['physical_pass'],'regional_plddt_pass':r['regional_plddt_pass'],'structure_sha256':r['structure_sha256'],'coordinates':coords.tolist()})
for c in cohorts:
 for e in c['evaluations']:e['selected_indices']=[index[x] for x in e['selected']]
for c in secondary['cohort_diagnostics']:
 for r in c['per_candidate']:r['index']=index[r['id']]
data={'summary':json.loads((R/'attempt-2/analysis/summary.json').read_text()),'candidates':sorted(visual,key=lambda x:x['index']),'cohorts':cohorts,'references':references,'diagnostics':secondary['cohort_diagnostics'],'ess':secondary['ess'],'visual_scope':'Rigid alignment to referenceA, then a common principal-axis view. Metrics independently align to each reference. C-alpha only; camera rotation is not dynamics.'}
(R/'site/data.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
for name in ['FINDINGS.md','SCIENTIFIC_SEAL_V2.json']:shutil.copy2(R/name,R/'site'/name)
shutil.copy2(R/'attempt-2/PROTOCOL.md',R/'site/PROTOCOL.md')
print('Projected192realcandidates,24cohorts,24ESStraces')
