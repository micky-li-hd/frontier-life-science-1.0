import numpy as np, os
from rdkit import Chem,RDConfig
from rdkit.Chem import AllChem, ChemicalFeatures, rdMolAlign
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize
rng=np.random.default_rng(43)
fac=ChemicalFeatures.BuildFeatureFactory(os.path.join(RDConfig.RDDataDir,'BaseFeatures.fdef'))
def features(m):
 f=fac.GetFeaturesForMol(m)
 return {k:set(i for x in f if x.GetFamily()==k for i in x.GetAtomIds()) for k in ['Donor','Acceptor','Hydrophobe','LumpedHydrophobe']}
def types(m):
 f=features(m);out=[]
 for a in m.GetAtoms():
  i=a.GetIdx();e=a.GetSymbol()
  out.append((e,i in f['Donor'],i in f['Acceptor'],i in f['Hydrophobe'] or i in f['LumpedHydrophobe']))
 return out
rad={'C':1.9,'N':1.8,'O':1.7,'S':2.0,'F':1.5,'Cl':1.8}
pdb='2F1G.pdb'
lines=open(pdb).readlines()
liglines=[l for l in lines if l.startswith('HETATM') and l[17:20]=='GNF' and l[21]=='A']
ref=Chem.MolFromPDBBlock(''.join(liglines)+'END\n',sanitize=False,removeHs=True)
ref=AllChem.AssignBondOrdersFromTemplate(Chem.RemoveHs(Chem.SDMolSupplier('GNF.sdf')[0]),ref)
center=ref.GetConformer().GetPositions().mean(axis=0)
rec=[]
for l in lines:
 if not l.startswith('ATOM  ') or l[21]!='A' or l[16] not in ' A':continue
 e=l[76:78].strip();name=l[12:16].strip();res=l[17:20].strip()
 if e not in rad:continue
 pos=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
 if np.linalg.norm(pos-center)>23:continue
 donor=(e=='N' and (name=='N' and res!='PRO' or res in ['ARG','LYS','HIS','ASN','GLN','TRP'])) or (e=='O' and res in ['SER','THR','TYR'] and name!='O')
 accept=(e=='O') or (e=='N' and res=='HIS' and name!='N')
 hyd=e=='C' and name not in ['C','CG','CD'] 
 rec.append((pos,(e,donor,accept,hyd)))
R=np.array([x[0] for x in rec]);rt=[x[1] for x in rec]
ril=Chem.RemoveHs(Chem.SDMolSupplier('riluzole.sdf')[0])
dec=Chem.MolFromSmiles('Nc1nc2cc(OC(F)(F)F)ccc2s1')
mols={'GNF':ref,'riluzole':ril,'positional_isomer':dec}
alltypes=set(t for m in mols.values() for t in types(m))
step=.5; N=45; origin=center-(N//2)*step
if os.path.exists('grid.npz'):
 dat=np.load('grid.npz'); grids={t:dat[str(t)] for t in alltypes}
else:
 xyz=np.indices((N,N,N)).reshape(3,-1).T*step+origin
 rr=np.array([rad[t[0]] for t in rt]);rd=np.array([t[1] for t in rt]);ra=np.array([t[2] for t in rt]);rh=np.array([t[3] for t in rt])
 grids={t:np.empty(len(xyz),dtype=np.float32) for t in alltypes}
 for j in range(0,len(xyz),500):
  dist=cdist(xyz[j:j+500],R)
  for t in alltypes:
   e,d,a,h=t; delta=dist-(rr+rad.get(e,1.8))
   score=-.035579*np.exp(-(delta/.5)**2)-.005156*np.exp(-((delta-3)/2)**2)+.840245*np.minimum(delta,0)**2
   if h:score-=.035069*rh*np.clip(1.5-delta,0,1)
   hb=(rd & a)|(ra & d)
   score-=.587439*hb*np.clip(-delta/.7,0,1)
   score[dist>8]=0
   grids[t][j:j+500]=score.sum(axis=1)
 grids={t:v.reshape((N,N,N)) for t,v in grids.items()}
 np.savez_compressed('grid.npz',**{str(t):v for t,v in grids.items()})
def run(m,label,nconf=8,starts=4):
 typ=types(m); unique=list(set(typ)); masks=[np.array([i for i,t in enumerate(typ) if t==u]) for u in unique]
 def score(x):
  q=(x-origin)/step;cl=np.clip(q,0,N-1.001)
  s=sum(float(map_coordinates(grids[u],cl[ix].T,order=1,mode='nearest',prefilter=False).sum()) for u,ix in zip(unique,masks))
  return s+float(((q-cl)**2).sum()*5)
 h=Chem.AddHs(m)
 ids=AllChem.EmbedMultipleConfs(h,numConfs=nconf,randomSeed=42,pruneRmsThresh=.5)
 if not len(ids):raise RuntimeError('embed')
 AllChem.MMFFOptimizeMoleculeConfs(h,maxIters=300)
 poses=[]
 for cid in ids:
  x=h.GetConformer(cid).GetPositions()[:m.GetNumAtoms()]
  x=x-x.mean(axis=0)
  for _ in range(starts):
   v0=np.r_[rng.uniform(-3,3,3),Rotation.random(random_state=rng).as_rotvec()]
   def coords(v):return Rotation.from_rotvec(v[3:]).apply(x)+center+v[:3]
   res=minimize(lambda v:score(coords(v)),v0,method='L-BFGS-B',bounds=[(-7,7)]*3+[(-6.3,6.3)]*3,options={'maxiter':130,'ftol':1e-7})
   poses.append((res.fun,coords(res.x)))
 best,xyz=min(poses,key=lambda z:z[0]);out=Chem.Mol(m);out.RemoveAllConformers()
 conf=Chem.Conformer(m.GetNumAtoms())
 for i,p in enumerate(xyz):conf.SetAtomPosition(i,p)
 out.AddConformer(conf)
 Chem.MolToMolFile(out,label+'_pose.mol')
 print(label,'conformers',len(ids),'starts',len(poses),'score',round(best,3),flush=True)
 if label=='GNF':
  print('fixed frame RMSD',round(rdMolAlign.CalcRMS(out,ref),3),'crystal score',round(score(ref.GetConformer().GetPositions()),3),flush=True)
 return xyz
print('center',center.round(2),'receptor atoms',len(R),'types',len(alltypes),flush=True)
for label,m in mols.items():run(m,label,12 if label=='GNF' else 8,8 if label=='GNF' else 4)
# Local perturbation control starting from the observed ligand.
typ=types(ref)
def fixed_score(x):
 q=(x-origin)/step;cl=np.clip(q,0,N-1.001)
 return sum(float(map_coordinates(grids[t],cl[i:i+1].T,order=1,mode='nearest',prefilter=False)[0]) for i,t in enumerate(typ))+float(((q-cl)**2).sum()*5)
x=ref.GetConformer().GetPositions()
for i in range(3):
 initial=x+rng.normal(0,.7,x.shape)
 # Rigid motion of the perturbed starting coordinates preserves their geometry.
 mid=initial.mean(axis=0)
 def moved(v):return Rotation.from_rotvec(v[3:]).apply(initial-mid)+mid+v[:3]
 opt=minimize(lambda v:fixed_score(moved(v)),np.zeros(6),method='L-BFGS-B',options={'maxiter':150})
 y=moved(opt.x)
 print('local perturbed control',i,'score',round(opt.fun,3),'unmapped RMS',round(np.sqrt(((y-x)**2).sum(axis=1).mean()),3),flush=True)

