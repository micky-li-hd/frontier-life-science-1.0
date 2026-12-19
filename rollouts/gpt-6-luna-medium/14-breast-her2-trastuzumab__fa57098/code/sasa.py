from Bio.PDB import MMCIFParser, ShrakeRupley
from Bio.Align import PairwiseAligner
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from copy import deepcopy
p=MMCIFParser(QUIET=True).get_structure('x','data/raw/1n8z.cif')[0]
for c in p:
 for r in list(c):
  if r.id[0]!=' ':c.detach_child(r.id)
sr=ShrakeRupley(n_points=300)
sr.compute(p,level='R')
bound={c.id:sum(r.sasa for r in c) for c in p}
fab=deepcopy(p);fab.detach_child('C')
rec=deepcopy(p);rec.detach_child('A');rec.detach_child('B')
sr.compute(fab,level='R');sr.compute(rec,level='R')
free={c.id:sum(r.sasa for r in c) for m in [fab,rec] for c in m}
print('bound SASA',bound,'separate SASA',free)
print('buried per chain', {k:round(free[k]-bound[k],1) for k in bound})
print('total buried',round(sum(free.values())-sum(bound.values()),1))
