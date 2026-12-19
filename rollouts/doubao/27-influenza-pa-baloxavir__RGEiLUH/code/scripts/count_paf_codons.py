#!/usr/bin/env python3
"""Count per-codon alleles from minimap2 PAF with cs tags.

Usage: minimap2 ... -c --cs ref.fa reads.fq.gz | python count_paf_codons.py REF_CDS sample_id out.json
Only primary, mapq>=20 alignments spanning >=60 reference bases are used.
"""
import json, re, sys, collections
from pathlib import Path
from Bio.Seq import Seq

ref_fasta=Path(sys.argv[1]); sample=sys.argv[2]; out=Path(sys.argv[3])
ref=''.join(x.strip() for x in ref_fasta.read_text().splitlines() if not x.startswith('>')).upper()
assert len(ref)%3==0
ncod=len(ref)//3
ref_codons=[ref[3*i:3*i+3] for i in range(ncod)]
ref_aa=[str(Seq(c).translate()) for c in ref_codons]

mapped=0; used=0; lowmapq=0; short=0; total=0
# Number of reads whose target alignment fully spans each codon, via start/end difference arrays.
start_delta=[0]*(ncod+1); end_delta=[0]*(ncod+1)
alt_counts=[collections.Counter() for _ in range(ncod)]
invalid=[0]*ncod
# cs parser tokens
token_re=re.compile(r'(:[0-9]+|\*[acgtnACGTN]{2}|[+-][acgtnACGTN]+|~[acgtnACGTN0-9]+)')

for line in sys.stdin:
    if line.startswith('@'): continue
    total+=1
    f=line.rstrip('\n').split('\t')
    if len(f)<12: continue
    try:
        mapq=int(f[11]); tstart=int(f[7]); tend=int(f[8]); alen=int(f[10])
    except ValueError:
        continue
    if tstart<0 or tend>len(ref) or tend<=tstart: continue
    mapped+=1
    if mapq<20:
        lowmapq+=1; continue
    if tend-tstart<60:
        short+=1; continue
    csi=next((i for i,x in enumerate(f[12:],12) if x.startswith('cs:Z:')),None)
    if csi is None: continue
    cs=f[csi][5:]
    used+=1
    c0=tstart//3
    c1=(tend-1)//3
    # Require the full three bases: codon c is covered if tstart<=3c and tend>=3c+3.
    first=(tstart+2)//3  # ceil(tstart/3), zero-based codon whose first base >= tstart
    last=(tend//3)-1     # codon whose third base <= tend (tend exclusive)
    if first<0: first=0
    if last>=ncod: last=ncod-1
    if first<=last:
        start_delta[first]+=1
        end_delta[last+1]+=1
    rpos=tstart  # zero-based reference position
    changes={}   # codon index -> [base0,base1,base2]
    bad=set()
    for tok in token_re.findall(cs):
        typ=tok[0]; val=tok[1:]
        if typ==':':
            n=int(val); rpos+=n
        elif typ=='*':
            rb=val[0].upper(); qb=val[1].upper()
            if 0<=rpos<len(ref):
                ci=rpos//3; off=rpos%3
                if ci not in changes:
                    changes[ci]=list(ref_codons[ci])
                changes[ci][off]=qb
            rpos+=1
        elif typ=='-':
            n=len(val)
            for rp in range(rpos,min(rpos+n,len(ref))): bad.add(rp//3)
            rpos+=n
        elif typ=='+':
            # Insertion between reference bases: mark adjacent codon as ambiguous.
            if 0<=rpos//3<ncod: bad.add(rpos//3)
        elif typ=='~':
            # Splice/intron-like operation; skip using numeric target length if present.
            m=re.search(r'(\d+)$',val)
            if m: rpos+=int(m.group(1))
    for ci,bases in changes.items():
        if ci in bad: continue
        codon=''.join(bases)
        if len(codon)==3 and set(codon)<=set('ACGT'):
            alt_counts[ci][codon]+=1
    for ci in bad:
        if 0<=ci<ncod: invalid[ci]+=1

coverage=[0]*ncod; cur=0
for c in range(ncod):
    cur+=start_delta[c]-end_delta[c]
    coverage[c]=cur

# affected reads = all non-reference codon observations plus invalid; WT = coverage - affected.
# alt_counts sums one codon per affected read; count total alt codons per c.
rows=[]
for c in range(ncod):
    alts=alt_counts[c]
    na=sum(alts.values()); ni=invalid[c]
    cov=coverage[c]
    wt=max(0,cov-na-ni)
    codon_counts={ref_codons[c]:wt}
    for codon,n in alts.items(): codon_counts[codon]=codon_counts.get(codon,0)+n
    aa_counts=collections.Counter()
    for codon,n in codon_counts.items():
        aa=str(Seq(codon).translate()) if set(codon)<=set('ACGT') else 'X'
        aa_counts[aa]+=n
    rows.append({'codon':c+1,'ref_codon':ref_codons[c],'ref_aa':ref_aa[c],'coverage':cov,
                 'wt_count':wt,'alt_reads':na,'invalid_reads':ni,
                 'codon_counts':dict(codon_counts),'aa_counts':dict(aa_counts)})

result={'sample':sample,'reference':ref_fasta.name,'reference_length_nt':len(ref),'total_paf_records':total,
        'mapped_records':mapped,'mapq_lt20':lowmapq,'short_lt60':short,'used_alignments':used,
        'positions':rows}
out.write_text(json.dumps(result))
print(sample,'total',total,'mapped',mapped,'used',used,'median_codon_coverage',
      sorted(r['coverage'] for r in rows)[len(rows)//2],flush=True)
