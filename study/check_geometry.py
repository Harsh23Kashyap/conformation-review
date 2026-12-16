"""Analytic unit fixtures only; these are not biological study results."""
import numpy as np
from shortlist import rmsd,choose,evaluate_selected
x=np.array([[0.,0,0],[1,0,0],[0,1,0],[0,0,1]])
r=np.array([[0.,-1,0],[1,0,0],[0,0,1]])
assert rmsd(x,x@r+np.array([4,-2,9]))<1e-12
assert abs(rmsd(x,x*2)-rmsd(x*2,x))<1e-12
c=[{'id':'a','confidence':.9,'ca':x},{'id':'b','confidence':.8,'ca':x@r+3},{'id':'c','confidence':.7,'ca':x*2}]
assert choose(c,2,'confidence')==['a','b']
assert choose(c,2,'diversity')==['a','c']
assert choose(list(reversed(c)),2,'diversity')==['a','c']
assert evaluate_selected(c,['a','c'],x,x*2)['worst_normalized']<1e-12
assert evaluate_selected(c,[],x,x*2)['worst_normalized'] is None
assert choose([],4,'diversity')==[]
try:rmsd(x,np.full_like(x,np.nan));raise AssertionError('NaN accepted')
except ValueError:pass
print('PASS rigid invariance, symmetry, distinct-state selection, stable ordering, empty/missing outcomes and nonfinite rejection. Analytic fixtures only.')
