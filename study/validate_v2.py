"""Independently check saved shortlist decisions after terminal collection."""
from pathlib import Path
import hashlib,json
import numpy as np
R=Path(__file__).resolve().parents[1]

def distance(a,b):
 x=np.asarray(a,dtype=float);y=np.asarray(b,dtype=float)
 x=x-x.mean(axis=0);y=y-y.mean(axis=0)
 h=x.T@y
 # Horn's quaternion eigenproblem, independent of the selector's SVD rotation.
 xx,xy,xz=h[0];yx,yy,yz=h[1];zx,zy,zz=h[2]
 q=np.array([[xx+yy+zz,yz-zy,zx-xz,xy-yx],
 [yz-zy,xx-yy-zz,xy+yx,zx+xz],
 [zx-xz,xy+yx,-xx+yy-zz,yz+zy],
 [xy-yx,zx+xz,yz+zy,-xx-yy+zz]])
 energy=np.sum(x*x)+np.sum(y*y)-2*np.linalg.eigvalsh(q)[-1]
 return float(np.sqrt(max(0,energy)/len(x)))

def main():
 assert not (R/'qa/independent-validation-v2.json').exists(),'Preserve the first independent validation receipt'
 collection=json.loads((R/'attempt-2/results/collection.json').read_text())
 assert collection['state']=='complete','Do not evaluate incomplete collection'
 assert len(collection['stages'])==15
 candidates=json.loads((R/'attempt-2/analysis/candidates.json').read_text())
 cohorts=json.loads((R/'attempt-2/analysis/cohorts.json').read_text())
 summary=json.loads((R/'attempt-2/analysis/summary.json').read_text())
 assert len(candidates)==192 and len(cohorts)==24
 lookup={r['id']:r for r in candidates};assert len(lookup)==192
 mapping={r['system_id']:r for r in json.loads((R/'inputs/reference-mapping.json').read_text())['systems']}
 systems=json.loads((R/'inputs/selected-systems.json').read_text())
 max_difference=0.;primary=[]
 for record in candidates:
  assert hashlib.sha256((R/record['id']).read_bytes()).hexdigest()==record['structure_sha256']
 for c in cohorts:
  available=sorted([r for r in candidates if r['system']==c['system'] and r['replicate']==c['replicate'] and r['pool']==c['pool'] and r['status']=='checked' and r['physical_pass'] and (c['gate']=='released_geometry' or r['regional_plddt_pass'])],key=lambda r:r['id'])
  assert len(available)==c['eligible_candidates']
  n=len(available);k=min(4,n);rank=sorted(range(n),key=lambda i:(-available[i]['confidence'],available[i]['id']))
  selections={'confidence':[available[i]['id'] for i in rank[:k]]}
  picked=rank[:1]
  while len(picked)<k:
   remaining=[i for i in range(n) if i not in picked]
   picked.append(min(remaining,key=lambda i:(-min(distance(available[i]['ca'],available[j]['ca']) for j in picked),available[i]['id'])))
  selections['diversity']=[available[i]['id'] for i in picked]
  system_index=next(i for i,s in enumerate(systems) if s['system_id']==c['system'])
  ids=np.random.default_rng(2026121606+10*system_index+c['replicate']).choice(n,k,replace=False).tolist() if n else []
  selections['random']=[available[i]['id'] for i in ids]
  m=mapping[c['system']];pos=m['shared_exact_residue_positions']
  refs=[np.asarray([ref['target_position_map'][str(i)]['ca'] for i in pos]) for ref in m['references']]
  denominator=distance(*refs);checked={}
  for result in c['evaluations']:
   selected=selections[result['policy']];assert selected==result['selected'],(c['system'],result['policy'],'selection')
   if selected:
    worst=max(min(distance(np.asarray(lookup[i]['ca'])[pos],ref) for i in selected) for ref in refs)/denominator
    max_difference=max(max_difference,abs(worst-result['worst_normalized']))
    assert np.isclose(worst,result['worst_normalized'],rtol=1e-6,atol=1e-6)
   else:worst=None;assert result['worst_normalized'] is None
   checked[result['policy']]=worst
  delta=checked['diversity']-checked['confidence'] if checked['diversity'] is not None and checked['confidence'] is not None else None
  if c['pool']=='guided' and c['gate']=='released_geometry':primary.append((c['system'],delta))
 assert len(primary)==6
 aggregate=float(np.mean([np.mean([v for name,v in primary if name==s['system_id']]) for s in systems])) if all(v is not None for _,v in primary) else None
 if aggregate is None:assert summary['primary_diversity_minus_confidence'] is None
 else:assert np.isclose(aggregate,summary['primary_diversity_minus_confidence'],atol=1e-6,rtol=1e-6)
 proof={'passed':True,'candidate_count':192,'comparison_count':24,'primary_cohorts':6,'independent_distance':'Horn quaternion largest eigenvalue, no selector imports','max_metric_difference':max_difference,'primary_recomputed':aggregate,'limits':'Checks saved physicality flags as inputs; not an independent physicality implementation or biological validation.'}
 (R/'qa/independent-validation-v2.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2))
if __name__=='__main__':main()
