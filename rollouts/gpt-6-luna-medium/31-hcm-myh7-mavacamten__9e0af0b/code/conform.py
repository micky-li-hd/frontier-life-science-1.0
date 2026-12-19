from Bio.PDB import MMCIFParser,Superimposer
import numpy as np
def chain(p):
 return MMCIFParser(QUIET=True).get_structure(p,'/app/analysis/'+p+'.cif')[0]['A']
def atoms(c):
 return {r.id[1]:r['CA'] for r in c if 'CA' in r and r.id[0]==' '}
for a,b in [('9YR7','9YRG'),('9YP9','9YP4'),('9GZ1','9TPJ'),('9GZ2','9TPK')]:
 try:
  x,y=atoms(chain(a)),atoms(chain(b))
  core=[i for i in range(100,401) if i in x and i in y and x[i].parent.resname==y[i].parent.resname]
  s=Superimposer();s.set_atoms([y[i] for i in core],[x[i] for i in core])
  rot,tran=s.rotran
  def coord(dic,idx):
   return np.mean([dic[i].coord for i in idx if i in dic],axis=0)
  seg=list(range(780,811)); pivot=list(range(700,721))
  vx=coord(x,seg)-coord(x,pivot);vy=coord(y,seg)-coord(y,pivot)
  angle=np.degrees(np.arccos(np.clip(np.dot(vx@rot,vy)/np.linalg.norm(vx)/np.linalg.norm(vy),-1,1)))
  delta=np.linalg.norm(coord(x,seg)@rot+tran-coord(y,seg))
  print(a,b,'core n',len(core),'RMSD',round(s.rms,2),'segment angle',round(angle,2),'centroid displacement',round(delta,2))
 except Exception as e: print(a,b,e)
