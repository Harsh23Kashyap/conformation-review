"""Supplement the immutable first analysis with source-evidence checks and diagnostics."""
from pathlib import Path
import json,hashlib
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
from validate_v2 import distance
R=Path(__file__).resolve().parents[1]
OUT=R/'attempt-2/analysis/secondary-evidence.json'
assert not OUT.exists(),'Do not overwrite the first supplementary evidence'
records=json.loads((R/'attempt-2/analysis/candidates.json').read_text())
cohorts=json.loads((R/'attempt-2/analysis/cohorts.json').read_text())
systems={r['system_id']:r for r in json.loads((R/'inputs/selected-systems.json').read_text())}
mapping={r['system_id']:r for r in json.loads((R/'inputs/reference-mapping.json').read_text())['systems']}
collection=json.loads((R/'attempt-2/results/collection.json').read_text());assert collection['state']=='complete'
reference={}
for stage in collection['stages']:
 if stage['kind']=='reference':
  f=R/stage['files'][0]['file'];reference[stage['system']]=np.load(f.with_name('plddt_'+f.stem+'.npz'))['plddt']
lookup={r['id']:r for r in records};ess={}
for r in records:
 f=R/r['id'];parsed=MMCIFParser(QUIET=True).get_structure('candidate',f)
 residues=[res for res in next(iter(parsed[0])) if res.id[0]==' ']
 assert ''.join(seq1(res.resname,undef_code='X') for res in residues)==systems[r['system']]['sequence']
 assert np.array_equal(np.array([res['CA'].coord for res in residues]),np.array(r['ca']))
 conf_path=R/r['confidence_file'];conf=json.loads(conf_path.read_text());plddt_path=R/r['plddt_file'];p=np.load(plddt_path)['plddt']
 assert hashlib.sha256(conf_path.read_bytes()).hexdigest()==r['confidence_sha256']
 assert hashlib.sha256(plddt_path.read_bytes()).hexdigest()==r['plddt_sha256']
 assert conf['confidence_score']==r['confidence']
 ref=reference[r['system']]
 passed=all(sum(float(x) for x in p[i:i+10])/10 >= .8*sum(float(x) for x in ref[i:i+10])/10 for i in range(len(p)-9))
 assert passed==r['regional_plddt_pass']
 if r['pool']=='guided':
  group=(r['system'],r['replicate'],float(conf['beta']))
  trace=conf['ess_trace'];assert len(trace)==201 and all(np.isfinite(trace))
  assert all(.9999<=x<=4.0001 for x in trace)
  if group in ess:assert ess[group]['trace']==trace,'Batch-shared ESS must agree across particles'
  else:ess[group]={'system':r['system'],'replicate':r['replicate'],'center_angstrom':float(conf['beta']),'trace':trace,'minimum':min(trace),'mean':sum(trace)/len(trace),'nonterminal_values_below_resample_threshold':sum(x<4/3 for x in trace[:-1]),'particles':4,'scope':'One shared201-value batch trace; ancestry indices are not emitted by source writer.'}
assert len(ess)==24
secondary=[];max_delta=0.
for c in cohorts:
 m=mapping[c['system']];pos=m['shared_exact_residue_positions'];refs=[np.array([r['target_position_map'][str(i)]['ca'] for i in pos]) for r in m['references']]
 denominator=distance(*refs)
 eligible=[r for r in records if r['system']==c['system'] and r['replicate']==c['replicate'] and r['pool']==c['pool'] and r['physical_pass'] and (c['gate']=='released_geometry' or r['regional_plddt_pass'])]
 per_candidate=[]
 for r in eligible:
  a,b=[distance(np.array(r['ca'])[pos],ref) for ref in refs]
  per_candidate.append({'id':r['id'],'closest_a':a,'closest_b':b,'normalized_a':a/denominator,'normalized_b':b/denominator})
 for result in c['evaluations']:
  selected=[r for r in per_candidate if r['id'] in result['selected']]
  assert result['selected_count']==len(selected)
  if selected:
   a=min(r['closest_a'] for r in selected);b=min(r['closest_b'] for r in selected)
   for actual,saved in [(a,result['closest_a']),(b,result['closest_b'])]:
    max_delta=max(max_delta,abs(actual-saved));assert np.isclose(actual,saved,atol=1e-6,rtol=1e-6)
   assert (max(a,b)<=.5*denominator)==result['dual_state_coverage']
   mean=np.mean([lookup[i]['confidence'] for i in result['selected']]);assert np.isclose(mean,result['mean_selected_confidence'])
  else:assert result['mean_selected_confidence'] is None
 full_worst=max(min(r['normalized_a'] for r in per_candidate),min(r['normalized_b'] for r in per_candidate)) if per_candidate else None
 secondary.append({'system':c['system'],'replicate':c['replicate'],'pool':c['pool'],'gate':c['gate'],'full_eligible_pool_worst_normalized':full_worst,'full_eligible_pool_dual_coverage':full_worst<=.5 if full_worst is not None else False,'per_candidate':per_candidate})
result={'passed':True,'candidate_coordinate_confidence_plddt_checks':192,'cohort_reference_metrics_checks':24,'maximum_closest_reference_difference':max_delta,'ess_unique_batches':24,'ess_particle_duplication_not_independence':True,'ess':list(ess.values()),'cohort_diagnostics':secondary,'lineage_available':False,'lineage_limit':'Source computes resample ancestry internally but does not propagate it to output; not reconstructable from ESS or final coordinates. No rerun/instrumentation.','physicality_independently_recomputed':False,'scope':'Supplement to retained first analysis; no change to selectors, thresholds, outcomes or collection.'}
OUT.write_text(json.dumps(result,indent=2)+'\n');print('Supplement passed:192candidateevidence,24cohorts,24ESSbatches; lineage unavailable')
