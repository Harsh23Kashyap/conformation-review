"""Audit saved evidence and the site projection without rerunning model inference."""
from pathlib import Path
import hashlib,json,math,copy
R=Path(__file__).resolve().parents[1]
seal=json.loads((R/'SCIENTIFIC_SEAL_V2.json').read_text())['files']
for name,digest in seal.items():assert hashlib.sha256((R/name).read_bytes()).hexdigest()==digest,name
absent=[];freeze=json.loads((R/'STUDY_FREEZE_V2.json').read_text())['files']
for name,digest in freeze.items():
 if not (R/name).exists():assert name.startswith(('upstream/','model-cache/')),name;absent.append(name);continue
 assert hashlib.sha256((R/name).read_bytes()).hexdigest()==digest,name
records=json.loads((R/'attempt-2/analysis/candidates.json').read_text());cohorts=json.loads((R/'attempt-2/analysis/cohorts.json').read_text());secondary=json.loads((R/'attempt-2/analysis/secondary-evidence.json').read_text());site=json.loads((R/'site/data.json').read_text());mapping={m['system_id']:m for m in json.loads((R/'inputs/reference-mapping.json').read_text())['systems']}
assert site['summary']==json.loads((R/'attempt-2/analysis/summary.json').read_text())
ids={r['id']:i for i,r in enumerate(records)}
for c in cohorts:
 for e in c['evaluations']:e['selected_indices']=[ids[i] for i in e['selected']]
assert cohorts==site['cohorts']
for c in secondary['cohort_diagnostics']:
 for r in c['per_candidate']:r['index']=ids[r['id']]
assert secondary['cohort_diagnostics']==site['diagnostics'] and secondary['ess']==site['ess']
assert len(records)==len(site['candidates'])==192
pairs=0
for i,(raw,visual) in enumerate(zip(records,site['candidates'])):
 assert visual['index']==i
 for key in ['id','system','replicate','pool','confidence','mean_plddt','physical_pass','regional_plddt_pass','structure_sha256']:assert raw[key]==visual[key],(i,key)
 pos=mapping[raw['system']]['shared_exact_residue_positions'];a=[raw['ca'][j] for j in pos];b=visual['coordinates'];assert len(a)==len(b)
 assert all(math.isfinite(x) for row in b for x in row)
 for j in range(len(a)):
  for k in range(j):
   da=sum((x-y)**2 for x,y in zip(a[j],a[k]));db=sum((x-y)**2 for x,y in zip(b[j],b[k]));assert abs(da-db)<1e-6,(i,j,k);pairs+=1
 ref=site['references'][raw['system']]['coordinates'][0]
 direct=math.sqrt(sum(sum((x-y)**2 for x,y in zip(p,q)) for p,q in zip(b,ref))/len(b))
 metric=next((x for c in site['diagnostics'] if c['system']==raw['system'] and c['replicate']==raw['replicate'] and c['pool']==raw['pool'] and c['gate']=='released_geometry' for x in c['per_candidate'] if x['id']==raw['id']),None)
 if metric:assert abs(direct-metric['closest_a'])<1e-6,(i,'A-frame RMSD')
for name in ['FINDINGS.md','SCIENTIFIC_SEAL_V2.json']:assert (R/name).read_bytes()==(R/'site'/name).read_bytes()
assert (R/'attempt-2/PROTOCOL.md').read_bytes()==(R/'site/PROTOCOL.md').read_bytes()
for name,digest in json.loads((R/'PUBLICATION_MANIFEST.json').read_text())['files'].items():assert hashlib.sha256((R/'site'/name).read_bytes()).hexdigest()==digest,name
print(json.dumps({'passed':True,'scientific_sealed_files':len(seal),'frozen_public_files_checked':len(freeze)-len(absent),'private_source_checkpoint_paths_explicitly_absent':len(absent),'candidate_rigid_projection_pairs_checked':pairs,'candidates':192,'cohorts':24,'ess_batches':24,'scope':'Saved evidence, exact metadata projection and rigid coordinate geometry. No model inference rerun or independent all-atom validity claim.'}))
