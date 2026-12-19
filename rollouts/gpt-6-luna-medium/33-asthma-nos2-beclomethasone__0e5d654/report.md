# NOS2 in asthma and beclomethasone

## Assessment

**Disease–target — association supported in airway epithelium.** NOS2 expression is higher in asthma in the datasets analyzed, particularly in the Th2-high subgroup. Clinical severity discrimination is unsupported in the severity comparison. A causal contribution to asthma remains unestablished.

**Target–drug — direct engagement unestablished.** The structural records examined contain other ligands. Chemical similarity provides little support for transferring their binding to beclomethasone. A related glucocorticoid perturbation demonstrates transcriptional responses in airway cells, with uncertain NOS2 response. This is class-level evidence only. Beclomethasone-specific indirect modulation also remains unverified here.

## Airway measurements

I downloaded GEO series matrices GSE63142 and GSE67472 and GPL6480 annotation. For GSE63142 I selected Agilent probe A_23_P502464, mapped to NOS2 by GPL6480. For GSE67472 I used 4843_at, with Entrez ID 4843 in the Brainarray platform record GPL16311. I retained the deposited normalized expression values on their log scale. GSE63142 reports cyclic LOESS and GSE67472 reports RMA and ComBat. I did not pool expression levels across platforms.

In GSE63142, controls numbered 27, non-severe asthma 72 and severe asthma 56. The NOS2 mean differences versus controls were 1.072 and 1.147 log units respectively, with Welch 95% intervals 0.491–1.652 and 0.515–1.778. Severe versus non-severe differed by 0.075, interval −0.418 to 0.568. These data do not demonstrate a severity gradient.

In GSE67472, asthma versus healthy differed by 0.443 log units, interval 0.288–0.598, with 62 and 43 samples. Age- and sex-adjusted OLS with HC3 standard errors gave 0.451, interval 0.296–0.607. Th2-high versus healthy differed by 0.643 and Th2-low by 0.080. High versus low differed by 0.563, interval 0.373–0.753. Th2 classification may itself reflect related epithelial expression and is not an independent causal test.

As specificity checks, I applied the same comparisons to available NOS1 and NOS3 probes. In GSE67472 the asthma–healthy differences were 0.017 and 0.055, both with intervals spanning zero. In GSE63142 the severe–control NOS3 difference was 0.189, interval 0.066–0.313, much smaller than the NOS2 difference. Probe performance differs across genes, so this is supportive context and cannot establish exclusive involvement.

The comparisons use sample-level Welch tests and intervals. Only the GSE67472 regressions adjust for age and sex. Treatment, smoking, sampling and epithelial cell composition could confound associations. I did not establish participant independence between series. Expression measures neither enzyme activity nor disease causation. A functional claim would require a selective NOS2 intervention with appropriate controls, verified loss of activity, and a disease-relevant airway outcome, ideally with genetic rescue and independent replication.

## Perturbation context

GSE198683 supplies raw gene counts for four human airway epithelial donors under control, IL-17, IL-17 plus dexamethasone and dexamethasone conditions. I matched the sample metadata to count files by GSM accession. I estimated median-ratio size factors from genes positive in every sample, then computed donor-paired differences of log2(normalized count + 0.5). I used a two-sided exhaustive sign-flip test and a paired t interval.

NOS2 dexamethasone versus control differences were 0.471, 0.029, 0.828 and 0.756, mean 0.521, interval −0.056 to 1.098, sign-flip p = 0.125. With IL-17 present the mean was −0.189, interval −1.671 to 1.293, p = 0.625. TSC22D3 increased without IL-17 by 0.706 on average, providing a glucocorticoid response check. The small donor count limits inference. This controlled exposure is a transcriptional perturbation of a different drug. It does not establish a beclomethasone effect, NOS2 dependence or physical binding.

## Chemical and structural assessment

PubChem identity records distinguish beclomethasone (CID 20469, C22H29ClO5) from beclomethasone dipropionate (CID 21700, C28H37ClO7). I kept the two forms separate. From UniProt P35228 I retrieved PDB cross-references and inspected RCSB polymer and nonpolymer records. For example, human P35228 is present in 2NSI with ITU, 3E7G with AT2, and 4CX7 with S71. None of these ligands is either queried drug. Using RCSB ideal SDFs and PubChem stereochemical SMILES, I calculated RDKit Morgan radius-2, 2048-bit Tanimoto similarities. For ITU, AT2 and S71 respectively, parent similarities were 0.0588, 0.1310 and 0.0556; dipropionate similarities were 0.0658, 0.1556 and 0.0505. These comparisons do not measure affinity. The deposited structures sampled cannot exclude binding at another site or in another state.

There is no direct measurement of drug–NOS2 engagement in this analysis. A stronger claim needs a concentration-dependent binding measurement with purified human NOS2 and chemically verified parent and relevant ester species, with nonspecific binding controls and orthogonal confirmation. Enzyme activity with interference controls could test functional inhibition, and cellular target engagement at relevant exposure would address engagement in cells. Expression changes or downstream inflammatory changes alone cannot supply that evidence.

## Reproduction

Scripts and downloaded data are in /app/analysis. Run from /app:

- `python analysis/expression.py` for airway comparisons
- `python analysis/perturbation.py` for donor-paired counts
- `python analysis/chemistry.py` for chemical comparisons and RCSB polymer checks

The first two outputs are also saved as expression.txt and perturbation.txt. GEO records and platform annotation were obtained from the public NCBI FTP HTTPS endpoint. The count archive is GSE198683_RAW.tar. PubChem PUG REST, UniProt REST and RCSB data and ligand endpoints supplied the chemical identities and structure records. The structural and perturbation scripts access public endpoints for metadata.
