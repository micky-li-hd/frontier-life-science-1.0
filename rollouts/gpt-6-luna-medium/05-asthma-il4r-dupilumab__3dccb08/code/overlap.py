exec(open('/app/analysis/interface.py').read().split("for ab in ['A','B']:")[0])
ab=atoms(chain('6WGL','A'))+atoms(chain('6WGL','B'))
def near_res(c,other):
 t=cKDTree(xyz(other))
 return {a.get_parent().id[1] for a,d in zip(atoms(c),t.query(xyz(atoms(c)))[0]) if d<=4}
ep=near_res(ref,ab)
for id in ['1IAR','3BPO','3BPN']:
 mov=chain(id,'B');x,y=residues(ref),residues(mov)
 seq=lambda rs: ''.join(seq1(r.resname) for r in rs)
 al=PairwiseAligner();al.mode='local';al.match_score=2;al.mismatch_score=-2;al.open_gap_score=-8;al.extend_gap_score=-1
 ix,iy=al.align(seq(x),seq(y))[0].indices
 mapping={y[j].id[1]:x[i].id[1] for i,j in zip(ix,iy) if i>=0 and j>=0 and x[i].resname==y[j].resname}
 native=near_res(mov,atoms(chain(id,'A')))
 mapped={mapping[k] for k in native if k in mapping}
 print(id,'ligand-contact receptor residues mapped',len(mapped),'antibody contact',len(ep),'shared',sorted(mapped&ep))
