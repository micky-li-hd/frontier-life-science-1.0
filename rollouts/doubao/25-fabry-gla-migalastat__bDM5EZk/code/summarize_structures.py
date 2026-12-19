import gemmi, gzip, os, json
for pdb in ['3GXN','3GXP','3HG2','3HG3','3HG4','3HG5','3S5Y','3S5Z','3TV8']:
    st=gemmi.read_structure(f'analysis/data/{pdb}.cif.gz')
    st.setup_entities()
    print('\n###',pdb,'models',len(st),'resolution',st.resolution)
    for ent in st.entities:
        if ent.entity_type==gemmi.EntityType.Polymer:
            print(' polymer',ent.name,'subchains',ent.subchains,'len',len(ent.full_sequence),'seq',(''.join(ent.full_sequence))[:40])
        else:
            print(' nonpoly',ent.name,'subchains',ent.subchains)
    model=st[0]
    for chain in model:
        residues=list(chain)
        hetero=[r for r in residues if r.het_flag=='H']
        print(' chain',chain.name,'nres',len(residues),'firstlast',[(r.name,r.seqid.num,r.seqid.icode) for r in residues[:2]+residues[-2:]],'hetero',[(r.name,r.seqid.num,len(r)) for r in hetero if r.name in ['DGJ','NOJ','GLA','GAL','NAG','SO4']])
