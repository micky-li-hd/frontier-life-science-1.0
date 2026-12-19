# ACLY, LDL and coronary disease

## Scope and data

I analyzed GLGC trans-ancestry LDL summary statistics, FinnGen R11 I9_CORATHER summary statistics, GTEx v8 median RNA TPM and ACLY single-tissue eQTL records, the PubChem bempedoic acid SDF, and RCSB ACLY structures. Scripts and extracted records are in /app/analysis and /app/data/raw. The coronary phenotype covers coronary atherosclerosis and does not cover all ASCVD.

## Disease–target

The evidence here supports **association and expression**, with limited convergence. It does not establish ACLY-mediated causality.

I used the Ensembl ACLY gene interval in GRCh37 for GLGC and GRCh38 for FinnGen. The respective tabix slices contained 896 LDL and 359 coronary rows. GLGC used the METAL effect and P value, with ALT as effect allele. The smallest LDL P in the interval was 1.005e-7 at rs12952040, A versus G, beta −0.0106, SE 0.0020. No interval LDL row crossed 5e-8. The smallest coronary P was 0.00154696 at rs190469337, A versus C, beta −0.288072, SE 0.090997. No coronary row crossed 5e-8. At rs12952040 the coronary beta was 0.012678 with P 0.191128. Thus the LDL lead provides no convincing coronary replication in this dataset.

I joined GTEx eQTLs to the trait records by rsID and checked allele agreement for the LDL–coronary comparison, reversing the coronary effect where the alleles were swapped. There were 238 allele-matched rows. The GTEx API returned 1,561 records across 17 tissues. The strongest eQTL was rs71155177 in thyroid, P 1.7601e-17, normalized effect 0.240344. The LDL lead rs12952040 also appeared in thyroid, P 1.74514e-8, normalized effect −0.226947. This is a shared marker, and the GTEx effect allele was not harmonized in this join. No liver eQTL records were returned. Absence from this API extract does not establish absence of liver regulation. The API is a selected set of associations, and the overlap cannot establish a common causal variant.

GTEx median TPM for ACLY was 12.95 in liver, 53.23 in coronary artery, 58.48 in aorta and 10.75 in skeletal muscle. Across tissue medians the median was 38.728. These bulk measurements support expression in relevant tissues, with substantial expression elsewhere. They do not measure enzyme flux or establish a disease effect. Tissue composition and sampling differ.

Gene boundaries do not isolate causal regulation. Linked variants may affect other genes, and the extracted variants are correlated. A credible causal assessment needs harmonized, dense cis-eQTL and trait statistics with ancestry-matched LD, conditional fine-mapping and colocalization, followed by a defensible cis instrument or functional perturbation with rescue. Coronary and LDL effects from these slices alone cannot establish mediation through LDL. No MR estimate is warranted here.

## Target–drug

The PubChem SDF yielded C19H36O5. The molecule contains carboxylic acids that could form a CoA thioester. Using RDKit, I hydrolyzed the thioester of the deposited W1K ligand to recover CoA, then joined its thiol to one acid of bempedoic acid in a chemical graph. The hypothetical product formula was C40H70N7O20P3S. This is a chemical construction and supplies no measurement of metabolic conversion or ACLY affinity.

RCSB 9R90 is a human ACLY cryo-EM model at 3.25 Å. Its W1K ligand is C43H68N7O19P3S. Hydrolysis gave C22H34O4, which did not match the PubChem drug graph. Thus this structure cannot establish the bempedoic acid interface. I counted protein residues within 4 Å of any W1K heavy atom using the deposited coordinates. There were 13 residues, including A Phe533, Arg576 and Ser577 and B Lys964 and Lys1018. These contacts include the CoA portion and are not an experimentally measured pocket for the proposed bempedoic acid product. Coordinates at this resolution do not establish precise interaction energies.

For a tissue-selectivity hypothesis I compared the candidate acyl-CoA synthetase SLC27A2 to ACLY using the same GTEx matrix. SLC27A2 median TPM was 87.18 in liver, 0.12 in coronary artery, 0.13 in aorta and 0.01 in skeletal muscle. Its median across tissues was 0.843. This supports a liver-enriched transcript proxy for potential activation capacity. It does not demonstrate that this enzyme converts the drug in those tissues. ACLY expression alone cannot establish tissue-selective inhibition.

The active-form hypothesis remains a **chemical prediction** in this analysis. The public structures examined do not directly measure parent or bempedoyl-CoA binding. Establishing engagement requires verified metabolite identity and formation measurements, purified human ACLY binding or inhibition measurements comparing both forms with controls, and a drug-derived complex or other interface measurement for pocket assignment. Tissue concentrations of both forms and target engagement across tissues would test selectivity. I did not establish those observations.

## Reproduction

- /app/analysis/genetics.py and cad.py extract public tabix slices. GLGC data are at https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/trans_ancestry/ and FinnGen at https://storage.googleapis.com/finngen-public-data-r11/summary_stats/ .
- /app/analysis/eqtl.py retrieves GTEx v8 ACLY associations from https://gtexportal.org/api/v2/association/singleTissueEqtl . The tissue matrix is from https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz .
- /app/analysis/integrate.py and integrate.log contain the joins and numerical summaries. /app/analysis/expression.py and expression.log contain the tissue summaries. /app/analysis/structure.py and chem_model.py analyze RCSB 9R90, W1K and the PubChem name-resolved SDF. The attempted RCSB chemical search failed validation and supplies no evidence of absence from the archive.
