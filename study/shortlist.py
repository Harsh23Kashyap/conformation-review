"""Reference-blind review shortlists and rigid-motion-invariant distances."""
import numpy as np

def rmsd(a,b):
 a=np.asarray(a,dtype=np.float64);b=np.asarray(b,dtype=np.float64)
 if a.shape!=b.shape or a.ndim!=2 or a.shape[1]!=3 or len(a)<3:raise ValueError('Need matching N-by-3 coordinates, N>=3')
 if not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError('Nonfinite coordinates')
 x=a-a.mean(0);y=b-b.mean(0);u,_,vt=np.linalg.svd(x.T@y);d=np.ones(3);d[-1]=np.linalg.det(u@vt);rotation=(u*d)@vt
 return float(np.sqrt(np.mean(np.sum((x@rotation-y)**2,axis=1))))

def distance_matrix(candidates):
 n=len(candidates);d=np.zeros((n,n),dtype=np.float64)
 for i in range(n):
  for j in range(i):d[i,j]=d[j,i]=rmsd(candidates[i]['ca'],candidates[j]['ca'])
 return d

def choose(candidates,k,policy,random_seed=2026121606):
 """Only candidate coordinates/confidence/IDs enter selection; never reference structures."""
 if k<1:raise ValueError('Review budget must be positive')
 candidates=sorted(candidates,key=lambda x:x['id']);n=len(candidates);k=min(k,n)
 if len({x['id'] for x in candidates})!=n:raise ValueError('Duplicate candidate IDs')
 if not n:return []
 rank=sorted(range(n),key=lambda i:(-float(candidates[i]['confidence']),candidates[i]['id']))
 if policy=='confidence':ids=rank[:k]
 elif policy=='random':ids=np.random.default_rng(random_seed).choice(n,k,replace=False).tolist()
 elif policy=='diversity':
  distances=distance_matrix(candidates);ids=[rank[0]]
  while len(ids)<k:
   remaining=[i for i in range(n) if i not in ids]
   ids.append(min(remaining,key=lambda i:(-min(distances[i,j] for j in ids),candidates[i]['id'])))
 else:raise ValueError('Unknown selection policy')
 return [candidates[i]['id'] for i in ids]

def evaluate_selected(candidates,selected,reference_a,reference_b):
 """Post-selection evaluation, deliberately separate from choose()."""
 lookup={c['id']:c for c in candidates};delta=rmsd(reference_a,reference_b)
 if delta<=1e-10:raise ValueError('Reference pair has no nonrigid difference')
 if not selected:return {'closest_a':None,'closest_b':None,'worst_normalized':None,'dual_state_coverage':False,'reference_rmsd':delta,'selected_count':0}
 closest=[min(rmsd(lookup[i]['ca'],r) for i in selected) for r in [reference_a,reference_b]]
 return {'closest_a':closest[0],'closest_b':closest[1],'worst_normalized':max(closest)/delta,'dual_state_coverage':max(closest)<=.5*delta,'reference_rmsd':delta,'selected_count':len(selected)}
