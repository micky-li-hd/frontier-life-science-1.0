#!/usr/bin/env python3
import json
from pathlib import Path
import gemmi
import numpy as np
from Bio import Align
from Bio.Seq import Seq

DATA = Path('/app/analysis/data')
st = gemmi.read_structure(str(DATA / '6NZP.cif.gz'))
st.setup_entities()
model = st[0]
chain = model['A']
lig = None
for residue in chain:
    if residue.name == 'LB7':
        lig = residue
        break
assert lig is not None
lig_atoms = [a for a in lig if a.element != gemmi.Element('H')]
rows = []
for residue in chain:
    if residue.name == 'LB7' or gemmi.find_tabulated_residue(residue.name).is_water():
        continue
    prot_atoms = [a for a in residue if a.element != gemmi.Element('H')]
    if not prot_atoms:
        continue
    best = 1e9
    pairs = []
    for pa in prot_atoms:
        for la in lig_atoms:
            dist = pa.pos.dist(la.pos)
            if dist < best:
                best = dist
            if dist <= 4.5:
                pairs.append((dist, pa.name, la.name, pa.element.name, la.element.name))
    if best <= 4.5:
        polar = [p for p in pairs if p[3] in ('N', 'O') and p[4] in ('N', 'O') and p[0] <= 3.6]
        rows.append({
            'auth_seq': residue.seqid.num,
            'residue': residue.name,
            'min_distance_A': round(best, 3),
            'contacts_4.5A': len(pairs),
            'polar_contacts_3.6A': sorted(pairs and polar or [], key=lambda x: x[0])[:8],
        })
rows.sort(key=lambda x: x['auth_seq'])
(DATA.parent / 'results').mkdir(exist_ok=True)
(DATA.parent / 'results' / 'tyk2_6NZP_contacts.json').write_text(json.dumps(rows, indent=2))
print('chain', chain.name, 'ligand', lig.name, 'ligand atoms', len(lig_atoms))
print('contact residues', len(rows))
for row in rows:
    print(row['residue'], row['auth_seq'], row['min_distance_A'], 'pairs', row['contacts_4.5A'], 'polar', [(round(x[0],2),x[1],x[2]) for x in row['polar_contacts_3.6A'][:3]])

# UniProt JH2 boundaries and ortholog mapping
accessions = {'TYK2':'P29597', 'JAK1':'P23458', 'JAK2':'O60674', 'JAK3':'P52333'}
seqs = {}
domains = {}
for gene, acc in accessions.items():
    j = json.loads((DATA / f'uniprot_{acc}.json').read_text())
    seq = j['sequence']['value']
    seqs[gene] = seq
    for feature in j['features']:
        if feature['type'] == 'Domain':
            start = feature['location']['start']['value']
            end = feature['location']['end']['value']
            desc = feature.get('description', '')
            if gene == 'TYK2' and start == 589:
                domains[gene] = (start, end)
            elif gene == 'JAK1' and start == 583:
                domains[gene] = (start, end)
            elif gene == 'JAK2' and start == 545:
                domains[gene] = (start, end)
            elif gene == 'JAK3' and start == 521:
                domains[gene] = (start, end)
print('JH2 domains', domains)

aligner = Align.PairwiseAligner()
aligner.mode = 'global'
aligner.substitution_matrix = Align.substitution_matrices.load('BLOSUM62')
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5

tyk2_start = domains['TYK2'][0]
tyk2_domain = seqs['TYK2'][tyk2_start-1:domains['TYK2'][1]]
mapping = {'TYK2': {i: i for i in range(tyk2_start, domains['TYK2'][1]+1)}}
for gene in ['JAK1','JAK2','JAK3']:
    start, end = domains[gene]
    other = seqs[gene][start-1:end]
    alignment = aligner.align(tyk2_domain, other)[0]
    a, b = alignment.aligned
    map_gene = {}
    for (ta, tb), (oa, ob) in zip(a, b):
        for offset in range(tb-ta):
            map_gene[int(tyk2_start + ta + offset)] = int(start + oa + offset)
    mapping[gene] = map_gene
    print(gene, 'alignment score', alignment.score, 'aligned blocks', list(zip(a.tolist(), b.tolist()))[:5])

# Contact positions from observed structure, plus PDB listed binding site for completeness
positions = sorted(r['auth_seq'] for r in rows)
table = []
for pos in positions:
    aa = seqs['TYK2'][pos-1]
    item = {'TYK2_pos': pos, 'TYK2_aa': aa}
    for gene in ['JAK1','JAK2','JAK3']:
        ortho = mapping[gene].get(pos)
        item[gene+'_pos'] = ortho
        item[gene+'_aa'] = seqs[gene][ortho-1] if ortho else None
        item[gene+'_same'] = item[gene+'_aa'] == aa if ortho else None
    table.append(item)
(DATA.parent / 'results' / 'jak_jh2_contact_orthologs.json').write_text(json.dumps(table, indent=2))
print('\ncontact ortholog table')
for item in table:
    print(item)
for gene in ['JAK1','JAK2','JAK3']:
    comparable = [x for x in table if x[gene+'_aa']]
    same = sum(x[gene+'_same'] for x in comparable)
    print(gene, f'{same}/{len(comparable)} identical contact residues')
