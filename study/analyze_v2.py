"""Analyze the frozen shortlist study only after terminal complete collection."""
from pathlib import Path
import json,hashlib,contextlib,io
import numpy as np
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
from shortlist import choose,evaluate_selected
R=Path(__file__).resolve().parents[1]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def structure(path,sequence):
 s=MMCIFParser(QUIET=True).get_structure('sample',path);chains=list(s[0]);assert len(chains)==1,'Expected single-chain output'
 res=[x for x in chains[0] if x.id[0]==' '];assert ''.join(seq1(x.resname,undef_code='X') for x in res)==sequence,'Generated residue mapping differs from input'
 assert all('CA' in x for x in res),'Missing C-alpha'
 ca=np.asarray([x['CA'].coord for x in res],dtype=float);assert np.isfinite(ca).all();return ca

def main():
 collection=json.loads((R/'attempt-2/results/collection.json').read_text());assert collection['state']=='complete','No outcome analysis of incomplete collection'
 assert len(collection['stages'])==15 and all(x['state']=='complete' for x in collection['stages'])
 for stage in collection['stages']:
  for f in stage['files']:assert digest(R/f['file'])==f['sha256'],f['file']
 assert not (R/'attempt-2/analysis').exists(),'Do not overwrite initial analysis'
 import mdtraj
 from boltz.utils.cif_to_xtc import filter_unphysical_traj
 mappings={x['system_id']:x for x in json.loads((R/'inputs/reference-mapping.json').read_text())['systems']}
 systems=json.loads((R/'inputs/selected-systems.json').read_text());cohorts=[];records=[]
 for system_index,sys in enumerate(systems):
  name=sys['system_id'];mapping=mappings[name];positions=mapping['shared_exact_residue_positions'];refs=[np.asarray([r['target_position_map'][str(i)]['ca'] for i in positions]) for r in mapping['references']]
  ref_stage=next(s for s in collection['stages'] if s['system']==name and s['kind']=='reference');ref_file=R/ref_stage['files'][0]['file'];ref_plddt=np.load(ref_file.with_name('plddt_'+ref_file.stem+'.npz'))['plddt']
  assert len(ref_plddt)==len(sys['sequence']) and np.isfinite(ref_plddt).all()
  for replicate in range(2):
   for pool in ['default','guided']:
    stage=next(s for s in collection['stages'] if s['system']==name and s['kind']==f'{pool}-{replicate}');candidates=[]
    for file in stage['files']:
     path=R/file['file'];record={'id':file['file'],'system':name,'replicate':replicate,'pool':pool,'structure_sha256':file['sha256'],'status':'unchecked'}
     try:
      ca=structure(path,sys['sequence']);conf_path=path.with_name('confidence_'+path.stem+'.json');conf=json.loads(conf_path.read_text());plddt_path=path.with_name('plddt_'+path.stem+'.npz');plddt=np.load(plddt_path)['plddt'];confidence=float(conf['confidence_score']);assert np.isfinite(confidence)
      assert len(plddt)==len(ref_plddt) and np.isfinite(plddt).all()
      relative_pass=bool(np.all(np.convolve(plddt,np.ones(10)/10,'valid')>=.8*np.convolve(ref_plddt,np.ones(10)/10,'valid')))
      with contextlib.redirect_stdout(io.StringIO()),contextlib.redirect_stderr(io.StringIO()):
       traj=mdtraj.load(str(path));physical_pass=filter_unphysical_traj(traj).n_frames==1
      candidate=dict(record,ca=ca.tolist(),confidence=confidence,physical_pass=physical_pass,regional_plddt_pass=relative_pass,mean_plddt=float(np.mean(plddt)),confidence_file=str(conf_path.relative_to(R)),confidence_sha256=digest(conf_path),plddt_file=str(plddt_path.relative_to(R)),plddt_sha256=digest(plddt_path),status='checked')
      candidates.append(candidate);record=candidate
     except Exception as e:record['error']=f'{type(e).__name__}: {e}'
     records.append(record)
    for gate in ['released_geometry','geometry_plus_relative_plddt']:
     eligible=[c for c in candidates if c['physical_pass'] and (gate=='released_geometry' or c['regional_plddt_pass'])]
     evaluations=[]
     for policy in ['confidence','diversity','random']:
      selected=choose(eligible,4,policy,2026121606+10*system_index+replicate)
      metric_candidates=[dict(c,ca=np.asarray(c['ca'])[positions]) for c in eligible]
      metrics=evaluate_selected(metric_candidates,selected,*refs)
      evaluations.append({'policy':policy,'selected':selected,'mean_selected_confidence':float(np.mean([c['confidence'] for c in eligible if c['id'] in selected])) if selected else None,**metrics})
     bypolicy={x['policy']:x for x in evaluations};delta=None
     if all(bypolicy[x]['worst_normalized'] is not None for x in ['confidence','diversity']):delta=bypolicy['diversity']['worst_normalized']-bypolicy['confidence']['worst_normalized']
     cohorts.append({'system':name,'replicate':replicate,'seed':stage['seed'],'pool':pool,'gate':gate,'expected_candidates':16,'checked_candidates':len(candidates),'eligible_candidates':len(eligible),'unchecked_candidates':16-len(candidates),'review_budget_shortfall':len(eligible)<4,'diversity_minus_confidence':delta,'evaluations':evaluations})
 primary=[x for x in cohorts if x['pool']=='guided' and x['gate']=='released_geometry'];assert len(primary)==6
 aggregate=None
 if all(x['diversity_minus_confidence'] is not None for x in primary):aggregate=float(np.mean([np.mean([x['diversity_minus_confidence'] for x in primary if x['system']==s['system_id']]) for s in systems]))
 summary={'collection_complete':True,'primary_complete':aggregate is not None,'primary_diversity_minus_confidence':aggregate,'primary_cohort_count':6,'independent_protein_count':3,'population_confidence_interval':None,'scope':'Three shortest released domain-motion systems; review-budget application study, not full source replication or proof of general biological improvement.','all_candidate_records':len(records),'all_comparisons':len(cohorts),'primary_cohorts':primary}
 out=R/'attempt-2/analysis';out.mkdir();(out/'candidates.json').write_text(json.dumps(records,indent=2)+'\n');(out/'cohorts.json').write_text(json.dumps(cohorts,indent=2)+'\n');(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
