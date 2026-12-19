#!/usr/bin/env python3
"""Map UniProt PA sequences to reference numbering and quantify pocket variation."""
import csv, json, re, collections, statistics
import re as regex
from pathlib import Path
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path(__file__).resolve().parents[2]
DATA=ROOT/'analysis/data'
RES=ROOT/'analysis/results'
records=json.load(open(DATA/'uniprot_pa/all_results.json'))

def classify(x):
    lineage=';'.join(x.get('organism',{}).get('lineage',[]))
    name=x.get('organism',{}).get('scientificName','')
    if 'Betainfluenzavirus' in lineage or 'Influenza B virus' in lineage or 'Influenza B virus' in name:
        return 'B'
    if 'Alphainfluenzavirus' in lineage or 'Influenza A virus' in lineage or 'Influenza A virus' in name:
        return 'A'
    return '?'

byacc={x['primaryAccession']:x for x in records}
ref_acc={'A':'P03433','B':'O36432'}
refs={sp:byacc[acc]['sequence']['value'] for sp,acc in ref_acc.items()}
for sp,seq in refs.items():
    print('REF',sp,ref_acc[sp],len(seq),seq[:30])

aligner=PairwiseAligner()
aligner.mode='local'
aligner.substitution_matrix=substitution_matrices.load('BLOSUM62')
aligner.open_gap_score=-10
aligner.extend_gap_score=-0.5

rows=[]; mappings={}; alignment_qc=[]
for idx,x in enumerate(records):
    sp=classify(x)
    if sp not in refs: continue
    acc=x['primaryAccession']; seq=x['sequence']['value']; ref=refs[sp]
    # Align to the full-length PA so C-terminal fragments cannot spuriously
    # match the isolated N-terminal domain. Only mapped ref positions 1-198
    # are retained for the site-frequency analysis.
    aln=aligner.align(ref,seq)[0]
    ref_blocks,q_blocks=aln.aligned
    qmap={}
    nter_covered=0; nter_identical=0; total_identical=0; total_aligned=0
    for (rs,re_),(qs,qe) in zip(ref_blocks,q_blocks):
        for off in range(re_-rs):
            r0=rs+off; q0=qs+off
            same=(ref[r0]==seq[q0])
            total_aligned+=1
            total_identical+=same
            if r0<198: # reference positions 1..198 (zero based 0..197)
                qmap[int(r0+1)]=int(q0+1)
                nter_covered+=1
                nter_identical+=same
    full_identity=total_identical/total_aligned if total_aligned else None
    nter_identity=nter_identical/nter_covered if nter_covered else None
    mappings[acc]={'species':sp,'qmap':qmap,'score':float(aln.score),'ref_covered':nter_covered,
                    'identity':nter_identity,'full_identity':full_identity,
                    'total_ref_positions_aligned':total_aligned}
    name=x.get('organism',{}).get('scientificName','')
    years=regex.findall(r'/((?:19|20)\d{2})(?=[/ )\]]|$)',name)
    hosts=[h.get('scientificName','') if isinstance(h,dict) else str(h) for h in x.get('organismHosts',[])]
    rows.append(dict(accession=acc,species=sp,organism=name,taxon_id=x.get('organism',{}).get('taxonId'),
                     reviewed='reviewed' in x.get('entryType',''),length=len(seq),year=years[-1] if years else '',
                     hosts=';'.join(hosts),nter_ref_positions=nter_covered,
                     nter_alignment_identity=round(nter_identity,5) if nter_identity is not None else '',
                     full_alignment_identity=round(full_identity,5) if full_identity is not None else '',
                     sequence=seq))
    if idx%500==0: print('aligned',idx,flush=True)

# Save mapping only for N-terminal positions.
with open(RES/'pa_sequence_position_map.json','w') as f:
    json.dump({acc:{'species':v['species'],'ref_to_query':v['qmap'],'score':v['score'],
                     'ref_covered':v['ref_covered'],'identity':v['identity'],'full_identity':v['full_identity']} for acc,v in mappings.items()},f)
with open(RES/'uniprot_pa_metadata.csv','w',newline='') as f:
    keys=['accession','species','organism','taxon_id','reviewed','length','year','hosts','nter_ref_positions','nter_alignment_identity','full_alignment_identity']
    w=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore'); w.writeheader(); w.writerows(rows)

# Counts at each reference position. Only sequences with an aligned residue count as denominator.
counts={sp:{p:collections.Counter() for p in range(1,199)} for sp in refs}
accs={sp:{p:collections.defaultdict(list) for p in range(1,199)} for sp in refs}
for row in rows:
    sp=row['species']; acc=row['accession']; seq=row['sequence']; qmap=mappings[acc]['qmap']
    for p,q in qmap.items():
        aa=seq[q-1]
        counts[sp][p][aa]+=1
        if len(accs[sp][p][aa])<200:
            accs[sp][p][aa].append(acc)

variants=[]; summary={}
for sp in refs:
    summary[sp]={}
    for p in range(1,199):
        c=counts[sp][p]; n=sum(c.values())
        if not n: continue
        standard={aa:k for aa,k in c.items() if aa in 'ACDEFGHIKLMNPQRSTVWY'}
        consensus=max(standard,key=standard.get) if standard else max(c,key=c.get)
        nonref=[(aa,k) for aa,k in c.most_common() if aa!=refs[sp][p-1]]
        variants.append(dict(species=sp,position=p,reference_aa=refs[sp][p-1],consensus_aa=consensus,
            n=n,consensus_count=c[consensus],consensus_freq=c[consensus]/n,
            reference_count=c[refs[sp][p-1]],reference_freq=c[refs[sp][p-1]]/n,
            n_distinct=len(c),variants=';'.join(f'{aa}:{k}:{k/n:.6g}' for aa,k in c.most_common() if aa!=consensus),
            nonreference_vs_ref=';'.join(f'{aa}:{k}:{k/n:.6g}' for aa,k in nonref)))
    freqs=[v['consensus_freq'] for v in variants if v['species']==sp and v['n']>=20]
    summary[sp]['positions_n_ge20']=len(freqs)
    summary[sp]['median_consensus_frequency']=statistics.median(freqs)
    summary[sp]['mean_consensus_frequency']=statistics.mean(freqs)
    summary[sp]['positions_ge95pct']=sum(f>=.95 for f in freqs)
    summary[sp]['positions_ge99pct']=sum(f>=.99 for f in freqs)
    summary[sp]['positions_100pct']=sum(f==1 for f in freqs)
    summary[sp]['n_records']=sum(r['species']==sp for r in rows)
    summary[sp]['records_with_ge180_mapped']=sum(r['species']==sp and r['nter_ref_positions']>=180 for r in rows)

with open(RES/'pa_position_variants.csv','w',newline='') as f:
    keys=['species','position','reference_aa','consensus_aa','n','consensus_count','consensus_freq','reference_count',
          'reference_freq','n_distinct','variants','nonreference_vs_ref']
    w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(variants)

# Structural pocket sets from contact analysis, manually unified by measured <=4 A contacts.
pocket_A=[20,21,24,26,34,36,37,38,41,80,108,119,120,130,134]
# Map A positions to B via pairwise alignment of the two N-terminal reference domains.
aln2=aligner.align(refs['A'][:198],refs['B'][:198])[0]
a2b={}
for (ars,are),(brs,bre) in zip(*aln2.aligned):
    for off in range(are-ars):
        a2b[int(ars+off+1)]=int(brs+off+1)
pocket=[]
for pa in pocket_A:
    pb=a2b.get(pa)
    pocket.append((pa,pb))
summary['A_to_B_position_map']={str(k):v for k,v in a2b.items()}

pocket_rows=[]
for pa,pb in pocket:
    for sp,p in [('A',pa),('B',pb)]:
        if p is None: continue
        v=next((x for x in variants if x['species']==sp and x['position']==p),None)
        if v:
            pocket_rows.append(dict(A_position=pa,B_position=pb,**v))
with open(RES/'pa_pocket_variants.csv','w',newline='') as f:
    keys=['A_position','B_position','species','position','reference_aa','consensus_aa','n','consensus_count',
          'consensus_freq','reference_count','reference_freq','n_distinct','variants','nonreference_vs_ref']
    w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(pocket_rows)

# A/B reference identity over aligned Nter and pocket.
ident=0; pairs=0; pocket_ident=0; pocket_pairs=0
for pa,pb in a2b.items():
    pairs+=1
    same=refs['A'][pa-1]==refs['B'][pb-1]
    ident+=same
    if pa in pocket_A:
        pocket_pairs+=1; pocket_ident+=same
summary['AB_reference']={'aligned_nter_positions':pairs,'identical_nter':ident,'identity_nter':ident/pairs,
                         'aligned_pocket_positions':pocket_pairs,'identical_pocket':pocket_ident,
                         'identity_pocket':pocket_ident/pocket_pairs if pocket_pairs else None}

# Full-length, ungapped subset: direct comparison of Nter with remainder, avoiding alignment uncertainty.
full_summary={}
for sp,ref in refs.items():
    exact=[r for r in rows if r['species']==sp and r['length']==len(ref) and r['sequence'][0]==ref[0]]
    # use only exact-length records; direct positional homology is appropriate for these PA CDSs.
    nter=[]; rest=[]
    for p in range(1,len(ref)+1):
        c=collections.Counter(r['sequence'][p-1] for r in exact)
        n=sum(c.values())
        if n<10: continue
        consensus=max((aa for aa in c if aa in 'ACDEFGHIKLMNPQRSTVWY'),key=lambda aa:c[aa])
        freq=c[consensus]/n
        if p<=198: nter.append(freq)
        else: rest.append(freq)
    full_summary[sp]={'n_exact_length':len(exact),'nter_median_consensus':statistics.median(nter),
                      'rest_median_consensus':statistics.median(rest),
                      'nter_mean_consensus':statistics.mean(nter),'rest_mean_consensus':statistics.mean(rest),
                      'nter_invariant_sites':sum(f==1 for f in nter),'nter_sites':len(nter),
                      'rest_invariant_sites':sum(f==1 for f in rest),'rest_sites':len(rest)}
summary['full_length_direct_comparison']=full_summary

# Explicit records at positions 36, 38, 119 (A numbering and mapped B).
special=[]
for pa in [36,38,119]:
    pb=a2b.get(pa)
    for sp,p in [('A',pa),('B',pb)]:
        if not p: continue
        for aa,acc_list in accs[sp][p].items():
            if aa==refs[sp][p-1]: continue
            for acc in acc_list:
                row=next(r for r in rows if r['accession']==acc)
                special.append(dict(A_position=pa,B_position=pb,species=sp,position=p,reference_aa=refs[sp][p-1],
                                    variant=aa,accession=acc,organism=row['organism'],year=row['year'],reviewed=row['reviewed']))
with open(RES/'pa_special_variant_records.csv','w',newline='') as f:
    keys=list(special[0]) if special else ['A_position']
    w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(special)

with open(RES/'pa_sequence_summary.json','w') as f:
    json.dump(summary,f,indent=2)
print(json.dumps(summary,indent=2))
print('\nPOCKET VARIATION')
for r in pocket_rows:
    print(r['species'],r['position'],r['reference_aa'],'n',r['n'],'consensus',r['consensus_aa'],
          f"{r['consensus_freq']:.4f}",'variants',r['variants'])
print('\nSPECIAL NONREF RECORDS',len(special))
for r in special:
    print(r['species'],r['position'],r['reference_aa']+r['variant'],r['accession'],r['year'],r['organism'])
