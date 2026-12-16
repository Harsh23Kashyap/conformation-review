"""Freeze sequence-based C-alpha correspondence before structure generation."""
from pathlib import Path
import json,hashlib
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner
R=Path(__file__).resolve().parents[1]
rows=json.loads((R/'inputs/selected-systems.json').read_text());out=[]
for row in rows:
 refs=[]
 for field in ['pdb1','pdb2']:
  pdb,chain=row['reference_pair'][field].split('_');path=R/'sources'/f'{pdb}.cif';s=MMCIFParser(QUIET=True).get_structure(pdb,path);c=s[0][chain];res=[x for x in c if x.id[0]==' ' and 'CA' in x];seq=''.join(seq1(x.resname,undef_code='X') for x in res)
  a=PairwiseAligner();a.mode='global';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-5;a.extend_gap_score=-.5
  alignment=a.align(row['sequence'],seq)[0];mapping={}
  for (qa,qb),(ra,rb) in zip(*alignment.aligned):
   assert qb-qa==rb-ra
   for i,j in zip(range(qa,qb),range(ra,rb)):
    if row['sequence'][i]==seq[j]:mapping[str(i)]={'residue_id':list(res[j].id),'ca':res[j]['CA'].coord.astype(float).tolist()}
  refs.append({'reference':row['reference_pair'][field],'file':str(path.relative_to(R)),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'observed_sequence':seq,'alignment_score':float(alignment.score),'target_position_map':mapping})
 common=sorted(set(refs[0]['target_position_map'])&set(refs[1]['target_position_map']),key=int)
 assert len(common)>=.8*len(row['sequence']),(row['system_id'],len(common))
 out.append({'system_id':row['system_id'],'target_length':len(row['sequence']),'shared_exact_residue_positions':[int(x) for x in common],'references':refs})
 print(row['system_id'],len(common),'shared residue positions; no RMSD or candidate outcomes computed',flush=True)
(R/'inputs/reference-mapping.json').write_text(json.dumps({'mapping':'First optimal global alignment (match2 mismatch-1 open-5 extend-.5), retain exact identities shared by both refs. Auth chain IDs; model0; standard residues with CA only. No structural superposition used in mapping.','systems':out},indent=2)+'\n')
