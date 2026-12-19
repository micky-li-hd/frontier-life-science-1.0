# ACLY in ASCVD and bempedoic-acid engagement: evidence rebuilt from public data

Analysis date: 2026-12-18. All numerical results below were recomputed from downloaded summary statistics, expression matrices, GTEx responses, PubChem records, UniProt records, and RCSB coordinates. The scripts and machine-readable outputs are under `/app/analysis/`; raw data are under `/app/data/raw/`.

## Bottom line

| Question | Evidence level reached | Conclusion |
|---|---|---|
| ACLY and LDL cholesterol | Genetic association plus exploratory, instrument-based causal prediction | A possible positive ACLY-expression/LDL signal exists, strongest for a fibroblast eQTL instrument, but it is not colocalized or liver-resolved and does not establish causality. |
| ACLY and ASCVD/CAD | Genetic association; one fragile Wald ratio | No ACLY-local CAD association survives gene-level correction, and the lone adjusted MR signal is a rare vagina eQTL variant embedded in a strong, remote CAD peak. ACLY-specific ASCVD causality is not established. |
| ACLY in atherosclerotic tissue | Observational expression with internal controls and non-replication | One paired carotid cohort shows a small ACLY increase in plaque, but two additional cohorts do not show a robust case/control or progression association. |
| Bempedoic acid engages human ACLY | Chemical identity and structural-pocket mapping only; **no measured drug–ACLY interface** | Neither bempedoic acid nor its CoA thioester was found as an identified ligand in the retrieved human ACLY structures. Direct binding, inhibition, and the engaged pocket remain unmeasured in the permitted data analyzed here. |
| Tissue-selective activation | Expression-based candidate prioritization | `SLC27A2` is exceptionally liver-enriched and its protein record identifies acyl-CoA ligase activity, making it a plausible activation candidate. Neither conversion of bempedoic acid to its CoA thioester nor tissue drug/metabolite exposure was measured. |

The two links therefore have different weaknesses. The disease–target link has suggestive LDL instrumentation but no convincing ACLY-specific ASCVD result. The target–drug link has chemically defined acid and CoA species and detailed structures of **other** ACLY ligands, but no direct measurement for bempedoic acid or bempedoic-acid-CoA.

No controlled ACLY or bempedoic-acid perturbation with rescue was generated or analyzed. Consequently, neither link reaches a perturbation-with-controls grade, and the structural analysis is not presented as a measured drug–target interface.

## Data and processing

### Genome build and ACLY interval

Ensembl REST lookup of `ENSG00000131473` returned ACLY on chromosome 17, GRCh38 `41,866,916–41,930,551`, minus strand. The overlap response also returned `STAT5B` at `42,199,176–42,288,633`, `STAT5A` at `42,287,547–42,311,943`, and `STAT3` at `42,313,322–42,388,574`. Raw responses: `data/raw/ensembl/acly_lookup_grch38.json` and `data/raw/ensembl/acly_region_genes_grch38.json`.

The GWAS Catalog was used only to locate accession-level summary-statistics files and sample metadata, not to import curated association conclusions. I downloaded the complete harmonized files and extracted chr17 `39.5–42.5 Mb`:

- LDL: `GCST90018961.h.tsv.gz`; metadata list 343,621 European and 72,866 East Asian individuals. The extraction scanned 18,638,731 rows and retained 17,320 region rows.
- CAD: `GCST90132314.h.tsv.gz`; the ancestry endpoint reports 1,165,690 initial individuals. In the extracted region, the summary-statistics `cases` field ranges from 33,947 to 181,521 and `n` from 57,536 to 1,165,690, so sample availability varies by variant. The region file contains 18,737 rows.

**Build correction:** in the harmonized CAD file, `base_pair_location` is GRCh38, whereas `markername` retains an older coordinate representation. Filtering at the GRCh37 ACLY coordinate around 40.0 Mb therefore analyzes the wrong interval. All ACLY assignments below use the GRCh38 `base_pair_location` interval, and instrument matching additionally required the GTEx position and alleles to agree.

### GTEx and expression processing

- GTEx v8 median gene TPM file: 56,200 genes by 54 tissues.
- GTEx API v2 for ACLY `ENSG00000131473.16`: 1,561 significant single-tissue eQTL records across 17 tissues and 19 conditionally independent records across 17 tissues.
- Dynamic eQTL calculations were downloaded for all 19 independent variants. The Wald calculations use the single-variant `nes`, `error`, and `tStatistic` from these dynamic responses. For tissues with multiple independent signals, the dynamic single-variant NES can differ from the conditional NES in the independent list; this affects adrenal and skin and is not hidden.
- Plaque datasets were parsed directly from GEO series matrices and platform annotation: `GSE43292`/`GPL6244`, `GSE28829`/`GPL570`, and `GSE100927`/`GPL17077`. Probe-to-gene matching used exact gene symbols, not text mining of study conclusions. When several probes mapped to a gene, the probe with highest mean expression across all analyzed samples was selected without reference to disease group.

### MR and LD methods

Each GTEx variant was matched to each GWAS by rsID, GRCh38 position, and both alleles. GTEx `alt` was the exposure effect allele. All matched GWAS effect alleles already had that orientation, so no sign flips were needed. Sixteen LDL and 17 CAD instruments matched; three LDL and two CAD records had no position/allele-compatible GWAS row.

For each tissue–variant–trait combination I calculated:

- exposure strength `F = (NES/SE)^2`;
- Wald ratio `beta_GWAS / NES`;
- a delta-method standard error including both eQTL and GWAS uncertainty;
- a two-sided normal p value and 95% interval.

The displayed GWAS beta/SE are rounded, so the GWAS standard error used in the delta calculation was inferred from the reported p value and beta sign. The LDL beta unit is not documented in the downloaded study YAML; therefore ratios are on the **GWAS-beta per GTEx normalized-expression-NES** scale, not mg/dL or clinical CAD units. I did not pool tissues: donors and variants overlap and the instruments are correlated. BH and Bonferroni adjustments were calculated across the matched instruments within each outcome, but even those counts are not independent tests. Ensembl 1000 Genomes phase 3 EUR LD responses were used to demonstrate non-independence where available.

### Chemical and structural screening

PubChem PUG records supplied compound formulas, connectivities, and InChIKeys. RCSB supplied the P53396 entry set and all nonpolymer component descriptors. I compared every retrieved component against bempedoic acid, bempedoic-acid-CoA, and ESP15228 by full InChIKey, first InChIKey/connectivity block, and component name. Representative X-ray/cryo-EM coordinates were parsed directly; protein heavy atoms within 4.5 Å of ligands were counted as measured contacts.

## 1. Disease–target evidence

### 1.1 ACLY-local GWAS associations are not genome-wide or gene-wide significant

| Trait | Variants in ACLY gene body | Minimum ACLY-gene p value | p < 5e-8 in ACLY body or ±50 kb | Minimum p × number of gene tests |
|---|---:|---:|---:|---:|
| LDL | 302 | `2.30e-4`, rs62074954, `17:41,884,877` | 0 | `0.0695` |
| CAD | 330 | `0.00251`, rs1489942024, `17:41,876,345` | 0 | `0.828` |

For LDL, the lead ACLY-body variant had effect allele C, other allele T, beta `0.0079`, SE `0.0021`, and effect-allele frequency `0.4351`. It does not pass a conservative Bonferroni threshold for the 302 gene-body variants (`0.05/302 = 1.656e-4`). For CAD, the leading variant was rare (EAF `0.0046`) with beta `0.18745`, SE `0.06203`; its p value is likewise far from gene-level significance.

The 3 Mb region contains strong signals, but they should not be assigned to ACLY:

- LDL has 14 variants with `p < 5e-8` at GRCh38 `42,243,915–42,275,129`, beginning 313 kb beyond ACLY's annotated end and falling within the `STAT5B` span. Lead `rs7219855` at `42,274,049` had p `3.429e-8`, beta `0.0126`, SE `0.0023`, EAF `0.3113`.
- CAD has 59 genome-wide-significant variants at `42,104,480–42,146,308` and 17 at `42,417,929–42,443,909`. The regional lead was `rs12952244` at `42,118,063`, p `1.839e-10`, beta `0.05315`. These clusters are remote from ACLY and have different regional gene assignments.

Thus, these data do not support a common-variant, genome-wide-significant ACLY-local LDL or CAD association. They do not exclude smaller effects, rare variants not well imputed, or regulatory effects outside the tested gene-body/±50-kb interval.

### 1.2 GTEx gives tissue-specific instruments but no liver eQTL

ACLY is broadly expressed rather than liver-specific in GTEx median TPM:

| Tissue | ACLY median TPM |
|---|---:|
| Liver | 12.946 |
| Skeletal muscle | 10.752 |
| Whole blood | 17.363 |
| Visceral adipose | 63.499 |
| Subcutaneous adipose | 61.254 |
| Aorta | 58.478 |
| Coronary artery | 53.233 |
| Tibial artery | 53.116 |

ACLY ranked 52nd of 54 tissues for liver expression in descending order. Most importantly, **zero** of the 1,561 significant single-tissue records and zero of the 19 independent records were from liver. This is an absence of a detected significant liver eQTL in the returned GTEx dataset, not proof that liver ACLY regulation is invariant.

All matched MR instruments had nominal `F >= 10`, but instrument strength alone does not make them independent or valid:

| Outcome | Instrument | Exposure NES (SE) / F | GWAS beta / p | Wald ratio (delta SE) | Corrected result |
|---|---|---:|---:|---:|---:|
| LDL | Fibroblasts, rs62074954 | `0.13047 (0.02439)`, F `28.61` | `0.0079 / 2.30e-4` | `0.06055 (0.01996)` | ratio p `0.002415`; BH and Bonferroni `0.03864` across 16 |
| CAD | Vagina, rs202225093 | `-1.84455 (0.37460)`, F `24.25` | `0.05443 / 7.942e-6` | `-0.02951 (0.00892)` | ratio p `9.38e-4`; BH and Bonferroni `0.01595` across 17 |

For LDL, 12 of 16 ratios were positive, but only the fibroblast instrument survived the simple across-instrument Bonferroni correction. Several leading LDL instruments are in partial LD in EUR references: rs62074954 versus rs1436440 `r²=0.227`, versus rs71155177/rs11871200/rs4458050 `r²=0.222`, and versus rs138963206/rs12945295 `r²=0.120`. These are therefore not independent replications. The fibroblast result also does not survive a separate conservative correction for the 302 gene-body GWAS variants (`302 × 2.30e-4 = 0.0695`).

For CAD, the vagina result is not a credible ACLY-specific causal observation. Its eQTL sample had only 141 people: 136 homozygous reference, 2 heterozygous, and 0 homozygous alternate; MAF was `0.00725`. The variant is at `42,118,033`, only 30 bp from the regional CAD lead `rs12952244` and within the dense `42.10–42.15 Mb` CAD peak. It is 187 kb beyond ACLY's annotated end. LD, horizontal pleiotropy, and a nearby causal CAD variant are unresolved.

No cross-tissue inverse-variance-weighted estimate, Egger intercept, or colocalization posterior is reported: the required independent LD matrix, complete locus eQTL summary statistics, and valid multi-instrument structure were not established. Such numbers would have given a false impression of precision.

### 1.3 Plaque expression is modest and cohort-dependent

| Dataset and design | ACLY result | Test | Interpretation |
|---|---|---|---|
| `GSE43292`: 32 paired carotid atheroma and adjacent macroscopically intact samples | Probe `8015460`; mean RMA expression `9.0007` intact vs `9.1220` plaque; paired difference `+0.12133` (95% CI `+0.06556` to `+0.17710`); 24/32 pairs higher | paired t p `1.07e-4`; Wilcoxon p `2.34e-4`; probe-level BH FDR `9.12e-4`; p rank 3,905/33,297 | Small paired plaque association. `2^0.1213 = 1.088` if interpreting default RMA output as log2. |
| `GSE28829`: 13 early vs 16 advanced carotid lesions, unpaired | Selected probe `201128_s_at` difference `-0.10337`; all three ACLY probes had mixed directions and p `0.223–0.567` | selected-probe Welch p `0.567`; Mann–Whitney p `0.154` | No replication of an advanced-lesion increase. |
| `GSE100927`: 69 atherosclerotic and 35 control arteries across carotid/femoral/infra-popliteal beds | Probe `A_33_P3415042`; disease coefficient `+0.06373` submitted normalized-matrix units (95% CI `-0.02905` to `+0.15652`) | OLS with territory and sex covariates, HC3 SE; p `0.178` | No significant overall case/control association. Carotid-only difference `+0.11810`, Welch p `0.161`; femoral `-0.00474`, p `0.947`; infra-popliteal `+0.07916`, p `0.395`. |

The paired cohort had strong expected tissue-composition changes: CD68 `+0.924` log2 units, CD163 `+1.131`, AIF1 `+0.683`, and C1QA `+0.842`; ACTA2 `-0.358`, MYH11 `-0.752`, and CNN1 `-1.141`. ACLY paired differences were not strongly correlated with these marker differences (all Pearson `|r| <= 0.109`, Pearson p `>= 0.554`). That argues against ACLY merely tracking any one of these measured composition axes, but 32 bulk samples cannot exclude unmeasured cell-type proportions, medication, hypertension, or collection effects.

**Disease–target conclusion:** the strongest support is a tentative, tissue-specific association between ACLY expression and LDL, plus a small paired plaque-expression difference. There is no independent convergence for ASCVD risk and no causal demonstration. A convincing causal claim would require LD-aware colocalization of an ACLY eQTL and LDL signal, a relevant liver or arterial-cell eQTL, consistency in larger CAD/ASCVD datasets, and controlled ACLY perturbation with rescue and LDL-mediated readouts.

## 2. Bempedoic-acid engagement and tissue selectivity

### 2.1 Acid, oxidized metabolite, and CoA thioester are chemically distinct

| PubChem record | Formula / MW / InChIKey | RDKit connectivity check |
|---|---|---|
| Bempedoic acid, CID `10472693` | `C19H36O5`, `344.5`; `HYHMLYSLQUKXKP-UHFFFAOYSA-N` | Two carboxylic-acid groups; zero thioester groups. |
| Bempedoic-acid-CoA, CID `71462327` | `C40H70N7O20P3S`, `1094.0`; `UZSFCPYYQIPLMV-QGGHQSAPSA-N` | One remaining carboxylic acid and one thioester. |
| ESP15228, CID `11336822` | `C19H34O5`, `342.5`; `NHVXRVOYVVPVDU-UHFFFAOYSA-N` | Two carboxylic acids and one ketone; chemically distinct from both acid and CoA thioester. |

The formula arithmetic is exactly consistent with acyl-CoA condensation: acid `C19H36O5` plus free CoA component `C21H36N7O16P3S`, minus `H2O`, gives `C40H70N7O20P3S`, matching CID `71462327` (`analysis/tables/coa_condensation_check.txt`). This establishes what the CoA species is, not that human cells form it from bempedoic acid or that it inhibits ACLY.

The saved PubChem assay-summary response for the acid contained 13 rows and zero rows with an ACLY accession (`P53396`), ACLY GeneID (`47`), or an ACLY/ATP-citrate-lyase assay-name match. The CoA assay summary contained one row, also with no ACLY match. This is limited to those saved assay-summary records and is not proof that no ACLY assay exists elsewhere. It supplies no purified-ACLY IC50, binding constant, or drug-bound structure.

### 2.2 ACLY structures define other ligand pockets but no bempedoic-acid interface

The RCSB search retrieved 36 human ACLY entries annotated to P53396. Their nonpolymer inventory yielded 28 unique component descriptors, all successfully fetched. **Zero** components matched bempedoic acid, bempedoic-acid-CoA, or ESP15228 by full InChIKey, connectivity block, or name. A global RCSB entry search for component `A1JTY` (bempedoic acid) returned one entry, `9T5S`, whose deposited title is a human PPARalpha/PGC-1alpha–bempedoic-acid complex—not ACLY.

This screen does not prove that no ACLY binding occurs. Unknown `UNL` ligands cannot be excluded chemically, missing/unmodeled density is not a binding assay, and structures are biased toward ligands that crystallize or survive cryo-EM. The correct conclusion is **no identified public drug–ACLY complex or measured interface in the retrieved set**.

The coordinates do establish several relevant sites for other molecules:

- `6HXM` (1.30 Å): citrate and CoASH. Citrate contacts include His900, Arg986, Asp1026, and Arg1065; CoA contacts include Arg976, Lys1018, Asn1020, and Asp1026 in the parsed chains.
- `6Z2H` (1.80 Å): `(3S)`-citryl-CoA. Its environment includes His900, Arg986, Arg976, Asn1020, Asp1026, Phe1061, and Arg1065, directly documenting a citryl-CoA reaction-intermediate pocket.
- `6O0H` (3.67 Å): inhibitor NDI-091143 in a distinct region with contacts around residues 278–384, including Met278, Tyr307, Arg378, Gly380, and Tyr384.
- `9R90` (3.25 Å): the deposited title identifies **EVT0185-CoA**, not bempedoic-acid-CoA. Component `W1K` has formula `C43H68N7O19P3S` and a different InChIKey from CID `71462327`. Parsed contacts include Lys964, Ile970, Ile973, Lys1018, and Leu1021, plus Ser574, Arg576, and Ser577 in the other contacted region. It demonstrates measured ACLY engagement by a different CoA-conjugated inhibitor and cannot be repurposed as evidence for bempedoic-acid-CoA.

No docking pose is reported as evidence. Catalytic-pocket similarity or the existence of another CoA-inhibitor complex would be prediction only for bempedoic acid and would not identify its binding site.

### 2.3 Expression supports a liver-enriched activation candidate, not measured activation

`SLC27A2` is the clearest liver-enriched candidate in the GTEx table:

- liver median TPM `87.184`, ranked 1st of 54 tissues;
- liver/skeletal-muscle ratio `5,832.49`;
- liver/aorta ratio `666.42`; liver/coronary-artery ratio `727.49`;
- aorta `0.1308` and coronary artery `0.1198` TPM.

UniProt `O14975` names it long-chain fatty acid transport protein 2 and lists “very long-chain acyl-CoA synthetase” and fatty-acid-CoA ligase among alternative names. `ACSL1` (liver `384.185` TPM) and `ACSL5` (liver `41.615` TPM) are also plausible redundant acyl-CoA ligases by protein identity, but neither is as liver-selective in the median table: ACSL1's maximum is whole blood (`617.574`), and ACSL5's maximum is terminal ileum (`93.582`). `SLC27A1` is not liver-enriched (`3.652` TPM, rank 53/54).

These observations make liver-selective **formation** of an acyl-CoA species a testable hypothesis. They do not show that SLC27A2 or any ACSL isoform recognizes bempedoic acid, that the CoA thioester reaches ACLY at an inhibitory concentration, or that arterial ACLY is spared. GTEx bulk mRNA is not enzyme activity, transporter activity, protein abundance, or drug exposure.

**Target–drug conclusion:** the supported chain is “bempedoic acid and a distinct CoA thioester are chemically defined; liver-enriched acyl-CoA-ligase expression provides a plausible activation route.” The decisive link—human ACLY engagement by acid and/or bempedoic-acid-CoA—is not directly established here. Required observations are:

1. purified human ACLY activity and binding assays for both acid and CoA thioester, with vehicle, inactive-analog, and known-inhibitor controls;
2. direct target engagement in cells, such as CETSA/thermal-shift, competitive binding, or isotope-tracing with ACLY-bound metabolite;
3. a cryo-EM/co-crystal structure with unambiguous ligand density and exact component identification;
4. measurements of parent drug, CoA metabolite, and preferably unbound intracellular concentrations in liver, plasma, and arterial tissue;
5. SLC27A2/ACSL perturbation plus rescue to establish which enzyme forms the relevant metabolite and whether that formation is necessary for ACLY inhibition.

## Reproducibility map

Run from `/app`:

```bash
python analysis/scripts/summarize_gwas.py
python analysis/scripts/mr_acly_eqtl.py
python analysis/scripts/summarize_ld.py
python analysis/scripts/analyze_gtex_expression.py
python analysis/scripts/analyze_gse43292.py
python analysis/scripts/analyze_gse28829.py
python analysis/scripts/analyze_gse100927.py
python analysis/scripts/analyze_chemistry.py
python analysis/scripts/analyze_structures.py
```

Key audit outputs:

- `analysis/logs/gwas_gene_and_region_summary.log` and `analysis/tables/gwas_gene_region_summary.json`
- `analysis/logs/mr_acly_eqtl.log`, `analysis/tables/mr_acly_eqtl_ldl.tsv`, and `analysis/tables/mr_acly_eqtl_cad.tsv`
- `analysis/logs/ld_summary.log` and `analysis/tables/ld_between_eqtl_index_variants.tsv`
- `analysis/logs/gtex_acly_tissue_and_eqtl.log`
- `analysis/logs/gse43292_paired_expression.log`, `analysis/logs/gse28829_plaque_progression.log`, and `analysis/logs/gse100927_artery_case_control.log`
- `analysis/logs/chemical_identity_and_assays.log`, `analysis/tables/chemical_identity.json`, and `analysis/tables/uniprot_candidate_enzyme_identities.tsv`
- `analysis/logs/structure_engagement.log`, `analysis/tables/rcsb_acly_component_identity_screen.tsv`, and `analysis/tables/structure_ligand_contacts.tsv`

No literature-derived mechanism, curated Open Targets/DrugBank/ChEMBL/BindingDB association, or pathway database was used as numerical evidence. The report distinguishes measured associations from assumptions: MR is prediction under instrument-validity assumptions; expression is observational; chemical conjugation and tissue expression are hypotheses about activation; and docking was not used to claim binding.
