from Bio.Align import PairwiseAligner,substitution_matrices
import requests
seq=lambda a:requests.get('https://rest.uniprot.org/uniprotkb/'+a+'.json',timeout=20).json()['sequence']['value']
a,b=seq('P31639'),seq('P13866')
al=PairwiseAligner();al.mode='global';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-10;al.extend_gap_score=-0.5
z=al.align(a,b)[0]
mapping={i+1:j+1 for i,j in zip(*z.indices) if i>=0 and j>=0}
sites=[75,79,80,83,84,87,95,98,99,102,157,286,287,290,291,321,453,454,457,526]
print('alignment score',z.score,'identity',sum(a[i-1]==b[j-1] for i,j in mapping.items()),len(mapping))
for i in sites:
 j=mapping.get(i);print(a[i-1]+str(i),b[j-1]+str(j) if j else '-')
