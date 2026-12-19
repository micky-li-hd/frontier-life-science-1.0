# IL4R in asthma and dupilumab engagement

## Bottom line

The two links do **not** reach the same evidentiary level.

| Link | Strongest evidence in this analysis | Judgment |
|---|---|---|
| IL4R regulation → asthma | Large asthma GWAS, a second FinnGen asthma resource, strong cis-eQTL instruments, Wald MR, approximate colocalization, LD-conditioned analyses | **Strong regional association and moderate/suggestive causal support for an IL4R expression effect.** It is not definitive causal proof because the locus has multiple signals, colocalization is window- and cell-context-dependent, and one-SNP MR cannot exclude horizontal pleiotropy. |
| That effect is mediated by Th2/IL-4/IL-13 | eQTL/colocalization in CD4 T cells, including an exploratory Th2 meta-analysis; receptor-interface analysis of IL-4 and IL-13 | **Consistent but not Th2-specific or pathway-specific.** CD4, Th17, effector-memory and Th2 datasets all show shared signals. These analyses contain no ligand-stimulated perturbation, IL-4/IL-13 measurement, pSTAT6 readout, or mediation experiment. |
| Dupilumab → IL-4Rα and occlusion of the shared cytokine interface | Direct X-ray co-crystal of dupilumab Fab with IL-4Rα, plus measured contacts and receptor buried surface area; cytokine-bound receptor structures for comparison | **Direct structural evidence of binding and strong geometric evidence of epitope overlap/steric occlusion.** This is not docking. Binding affinity and functional neutralization were not measured here. |

Thus the drug–receptor link is directly observed, while the complete genetic-to-Th2-to-asthma chain remains **incompletely established**.

In explicit evidence-level terms: **association** is strong; **causal inference** is supported by cis-MR and colocalization but not decisive; **perturbation with controls** is absent for the genetic/Th2 link; **direct measurement** is present for the antibody–receptor complex; and **convergence** occurs across several QTL datasets and the IL-4/IL-13 structural comparisons, without establishing Th2 specificity.

## Data and processing

All coordinates below are GRCh38. Ensembl REST returned IL4R as `ENSG00000077238`, chr16:27,313,462–27,365,558, with canonical transcript `ENST00000395762`.

- **Asthma GWAS:** the harmonised `GCST90399686.h.tsv.gz` summary-statistics file was located through the GWAS Catalog file index; its supplied YAML labels the trait Asthma. I used only the downloaded statistics, not curated association statements. The largest per-SNP counts are 121,940 European cases and 1,254,131 controls (1,376,071 total, matching the YAML sample size); per-SNP counts vary. I extracted chr16:26.8–27.9 Mb and excluded `is_strand_flip=yes` and `is_diff_AF_gnomAD=yes`.
- **Second asthma resource:** FinnGen R12 `J10_ASTHMA_EXMORE`, 59,100 cases and 259,839 controls. The manifest and regional summary statistics were downloaded from FinnGen. Sample overlap with the larger meta-analysis was not audited, so I do not call this an independent replication.
- **Expression QTLs:** eQTL Catalogue release 8 Parquet/near-raw summary statistics for GTEx v10 blood (`QTD000356`, n=800) and lung (`QTD000271`, n=601), OneK1K Tcm (`QTD000891`, n=997) and TEM (`QTD000892`, n=653), BLUEPRINT CD4 T cells (`QTD000031`, n=167), Schmiedel Th2 memory (`QTD000454`, n=89), Th17 (`QTD000444`, n=89), Th1 (`QTD000449`, n=82), and anti-CD3/CD28-activated CD4 cells (`QTD000484`, n=89), DICE Th2 (`QTD001017`, n=77), Nathan CD4 Th2 (`QTD000677`, n=200), CD161+ Th2 (`QTD000668`, n=188), and corresponding Th1/Th17/Treg/CCR4+ICOS+ controls. GTEx blood transcript-revision events came from `QTD000359`.
- **LD:** 503 EUR samples from the high-coverage 1000 Genomes phased chr16 VCF were used to calculate dosage correlations for 1,825 exact allele-matched variants.
- **Structures:** RCSB PDB `6WGL` (dupilumab Fab heavy chain A/light chain B plus IL-4Rα C; 2.82 Å), `1IAR` (IL-4 A plus IL-4Rα B; 2.30 Å), and `3BPO` (IL-13 A, IL-4Rα B and IL13RA1 C; 3.00 Å). PDB `DBREF` maps all three receptor chains to UniProt `P24394`; in the used ranges UniProt numbering is PDB residue number +25.

For QTL/GWAS merging I required the same position, reference allele and effect allele, rather than matching by rsID alone, and retained SNPs with positive standard errors. Wald ratios were `beta_GWAS / beta_eQTL`, with the delta-method standard error including both GWAS and eQTL uncertainty. The single-instrument F statistic is `(beta_eQTL/se_eQTL)^2`. Approximate Bayes colocalization used the Wakefield ABF and standard coloc hypotheses with `p1=p2=1e-4`, `p12=1e-5`, and prior effect-SD defaults of 0.15 for eQTL and 0.20 for GWAS. The implementation passed synthetic controls: the same-signal dataset gave PP.H4 approximately 1, distinct signals gave PP.H3 approximately 1, and null/single-trait controls favored the corresponding hypotheses.

The Th2 meta-analysis was an exploratory fixed-effect inverse-variance combination of Nathan Th2, Schmiedel Th2 and DICE Th2 after exact allele harmonization (nominal total n=366). These datasets use different single-cell/bulk processing, and sample overlap was not directly audited, so its p-values should be read as sensitivity evidence rather than a new definitive discovery.

## Link 1: IL4R and asthma

### Association is strong, but the locus is not a single clean IL4R signal

In FinnGen, the smallest regional p-value was at `rs144651842` (chr16:27,344,903; beta=-0.12748, SE=0.012531, p=2.6146e-24). The common IL4R-region variant `rs2283563` was also strongly associated (beta=0.055677, SE=0.006631, p=4.5899e-17). A separate IL21R-proximal variant, `rs76715626`, had p=5.1654e-20 (beta=-0.130574), showing that the association peak extends beyond IL4R.

In GCST90399686 after the QC filters, `rs4787951` was the strongest regional row I extracted (beta=0.048037, SE=0.005214, p=3.15e-20; 121,940 cases/1,254,131 controls). The IL4R cis-eQTL instruments used below also had clear asthma associations:

| Instrument/context | eQTL beta (SE), p | Asthma beta (SE), p | Wald theta (95% CI), p; F |
|---|---|---|---|
| `rs8060025`, GTEx blood total IL4R | 0.194945 (0.017553), 1.29e-26 | -0.032217 (0.004993), 1.098e-10 | **-0.1653** (-0.2233 to -0.1072), 2.41e-8; F=123.35 |
| `rs1110470`, OneK1K Tcm IL4R | 0.185141 (0.030027), 1.03e-9 | -0.031531 (0.004738), 2.823e-11 | **-0.1703** (-0.2441 to -0.0965), 6.09e-6; F=38.02 |

These ratios are in asthma log-OR per eQTL effect unit, not per molecule or per absolute expression unit. Their negative direction means that the allele associated with higher measured total IL4R expression was associated with lower asthma risk for these instruments.

An LD-informed approximate conditional analysis using the 1000 Genomes reference also showed residual regional complexity. After conditioning on `rs2283563` and `rs4787427`, `rs6498011` still had conditional p=0.00710; after all five forward-selected variants it had p=0.0174. This analysis was restricted to 1,825 eQTL/GWAS/LD-shared variants and is not a complete fine-mapping of every rare or IL21R-region variant.

### Colocalization supports a shared signal in some contexts, but is not globally stable

Default-prior results and sensitivity over 27 prior combinations per window (eQTL effect SD 0.10/0.15/0.30, GWAS SD 0.10/0.20/0.40, p12 5e-6/1e-5/5e-5) were:

| eQTL context | Window | Default PP.H4 | PP.H4 range across priors | Interpretation |
|---|---:|---:|---:|---|
| GTEx blood total | IL4R transcript/isoform region, 27.340–27.365 Mb | 0.954 | 0.909–0.991 | Strong local shared-signal approximation |
| GTEx blood total | 27.330–27.350 Mb | 0.758 | 0.606–0.941 | Supportive but less clean |
| GTEx blood total | Gene +/-250 kb | 1.14e-7 | 5.63e-8–5.96e-7 | Broad window favors distinct signals (PP.H3 approximately 1) |
| OneK1K TEM | Whole tested region | 0.713 | 0.463–0.926 | Moderate, prior-sensitive support |
| OneK1K TEM | Gene +/-250 kb | 0.726 | 0.481–0.930 | Similar |
| Th2 inverse-variance meta-analysis | Whole tested region | 0.787 | 0.593–0.949 | Supportive under one-causal-variant approximation |
| Th2 meta-analysis | Gene +/-250 kb | 0.794 | 0.606–0.951 | Similar |
| Th2 meta-analysis | Total-eQTL lead side, 27.20–27.33 Mb | 0.912 | 0.788–0.981 | Stronger local support |

Individual Th2 datasets were less uniform: region-wide PP.H4 was 0.691 for Nathan Th2, 0.372 for Schmiedel Th2 and 0.043 for DICE Th2. The meta-analysis gained precision by combining them, but that does not remove the assumption of one shared causal variant.

There is also an important discordant isoform result. The GTEx blood transcript event `ENST00000563787` had a very strong QTL at `rs2074572` (beta=0.640207, SE=0.044906, p=4.77e-41). Its Wald ratio with asthma was positive (theta=0.06089, p=3.23e-10), but colocalization strongly favored distinct signals: region-wide PP.H3=0.999995 and PP.H4=5.35e-6; even the 25 kb window had PP.H4=1.36e-5. I therefore do **not** use that positive ratio as evidence for an asthma-causing IL4R isoform or as a simple “more IL4R is harmful” claim.

As a neighboring-gene control, IL21R eQTLs in GTEx blood, OneK1K TEM and Nathan Th2 did not colocalize strongly with asthma in the tested region (region-wide PP.H4=0.012, 0.058 and 0.078, respectively). However, those IL21R eQTLs were themselves weak, so this control does not exclude an IL21R mechanism in another cell state.

### Causal verdict

The concordant cis-eQTL ratios, large F statistics and local colocalization make a causal IL4R expression effect plausible and arguably more than a raw GWAS association. The appropriate label is **suggestive-to-moderate causal support, with convergence across expression datasets**, not definitive causal proof. The main unresolved genetic issues are multiple regional causal signals, possible horizontal pleiotropy through neighboring genes or correlated variants, unknown GWAS/eQTL sample overlap, and the one-causal-variant approximation used in coloc. Multi-signal fine-mapping and independent replication are still needed.

## Link 2: Th2/IL-4/IL-13 mediation is not established

The Th2-specific analysis did produce a directionally consistent ratio. For `rs6498011` in the three-study Th2 meta-analysis, eQTL beta=0.175230 (SE=0.047872, p=2.52e-4), asthma beta=-0.031698 (p=8.04e-11), and Wald theta=-0.1809 (95% CI -0.2921 to -0.0697; p=0.00143; F=13.40). For this instrument, between-study heterogeneity was low-to-moderate and not statistically resolved (Cochran Q=2.465, df=2, p=0.292; I²=18.9%).

That result cannot be labeled Th2-specific. In the same GCST harmonization:

- Schmiedel Th17 memory had region-wide PP.H4=0.959;
- BLUEPRINT total CD4 T cells had PP.H4=0.939;
- OneK1K TEM had PP.H4=0.713;
- Nathan Th2 had PP.H4=0.691;
- Schmiedel Th2 had PP.H4=0.372;
- DICE Th2 had PP.H4=0.043;
- GTEx lung had PP.H4=0.344 and OneK1K Tcm had PP.H4=0.011.

Thus the data support a shared CD4/effector-cell regulatory component, but not a unique Th2 causal mediation path. Moreover, the expression datasets are predominantly resting/naive-state measurements; the anti-CD3/CD28-activated CD4 dataset had region-wide PP.H4=0.359, and none measured IL-4/IL-13 stimulation, receptor protein, phospho-STAT6, or downstream cytokine output.

**Missing observation for this link:** a controlled perturbation showing that the asthma-associated regulatory allele changes IL4R surface expression or signaling in a relevant Th2/effector T-cell or airway cell state. The decisive experiment would use isogenic allele editing or CRISPRi/CRISPRa of the candidate enhancer/transcript, non-targeting and rescue controls, IL-4 and IL-13 challenges separately and together, and measurements of IL4R protein, pSTAT6 and downstream transcriptional/cytokine responses. Larger ligand-stimulated Th2 and airway eQTL/sQTL datasets, allele-specific expression, multi-signal fine-mapping, and multivariable MR with independent IL-4/IL-13 pathway instruments would further test mediation. Without those data, structural convergence of IL-4 and IL-13 on IL-4Rα is pathway architecture, not proof that the asthma GWAS effect travels through that pathway.

## Link 3: dupilumab directly binds IL-4Rα and overlaps the IL-4/IL-13 interface

### Direct complex and contact definition

The `6WGL` structure header explicitly identifies **dupilumab Fab heavy and light chains** and human **interleukin-4 receptor subunit alpha**. I treated receptor chain C and antibody chains A/B as the binding unit. For comparison, `1IAR` provided the IL-4–IL-4Rα complex and `3BPO` provided IL-13–IL-4Rα; IL13RA1 chain C was excluded from the IL-13 interface calculation so that the reported receptor buried surface is specific to IL-13 rather than the whole heterotrimer.

Heavy-atom contacts were calculated with a KD-tree and a 4.5 Å residue-contact cutoff. Buried surface area was calculated with Shrake–Rupley (500 points, 1.4 Å probe) on the isolated receptor versus receptor plus the selected partner.

| Interface | Receptor contact residues | Receptor-side BSA (Å²) |
|---|---:|---:|
| Dupilumab–IL-4Rα (`6WGL`) | 15 | 953.96 |
| IL-4–IL-4Rα (`1IAR`) | 17 | 754.97 |
| IL-13–IL-4Rα (`3BPO`) | 14 | 651.01 |

At 4.5 Å, dupilumab contacted 9 of the 17 IL-4 receptor-contact residues and 6 of the 14 IL-13 receptor-contact residues:

- Dupilumab/IL-4 overlap: UniProt **64, 66, 68, 91, 92, 93, 94, 96, 97**.
- Dupilumab/IL-13 overlap: **64, 66, 92, 94, 96, 97**.
- IL-4 and IL-13 themselves shared 12 receptor contacts: **38, 64, 66, 92, 94, 95, 96, 97, 152, 156, 207, 208**.
- Dupilumab overlapped **6 of those 12 shared cytokine-contact residues (50%)**: **64, 66, 92, 94, 96, 97**.

The result was not an artifact of one cutoff. At 3.5/4.0/4.5/5.0 Å, the dupilumab-versus-shared-cytokine overlap was 3/5/6/7 residues. The three contacts retained at 3.5 Å were 66, 92 and 97.

### Steric model and limits

As a geometric occlusion check, I superposed the IL-4Rα D1 domain (UniProt 26–120) from `6WGL` onto each cytokine-bound receptor and transformed only the Fab. The superpositions used 95 Cα atoms for IL-4 (RMSD 0.652 Å) and 94 for IL-13 (RMSD 0.768 Å). In that model, 12 of 17 IL-4 ligand residues that contacted the receptor and 6 of 15 such IL-13 ligand residues had at least one transformed Fab atom within 2.5 Å. At 4.5 Å, the corresponding counts were 15/17 and 10/15.

This supports substantial physical occlusion of both ligand interfaces. It is a rigid-body superposition model, **not** an observed dupilumab–IL-4Rα–IL-4/IL-13 ternary complex, and the short interatomic distances were not relaxed by molecular dynamics. The direct crystallographic Fab–receptor observation and the shared contact residues are the primary evidence; the clash model is supplementary.

**Drug-link verdict:** binding to the IL-4Rα extracellular domain is directly measured by the co-crystal, and occupancy/masking of the shared IL-4/IL-13 interface is strongly supported by residue overlap and steric geometry. No antibody docking score was used. This analysis did not determine a dissociation constant, neutralization IC50, or inhibition of pSTAT6; those would require SPR/BLI/ITC and ligand-specific cell signaling assays, and a competition assay or ternary structure would directly confirm mutually exclusive binding.

## Reproducibility and traceability

Key machine-readable outputs:

- MR estimates: `/app/analysis/results/mr_gcst90399686_targeted.tsv` and `/app/analysis/results/nathan_th2_targeted_mr.tsv`.
- Main GCST colocalization: `/app/analysis/results/coloc_gcst90399686_all.tsv`; all release-8 tissue contexts: `/app/analysis/results/coloc_all_il4r_contexts_gcst.tsv`.
- Prior sensitivity: `/app/analysis/results/coloc_gcst_prior_sensitivity.tsv` and `coloc_gcst_prior_sensitivity_summary.tsv`.
- Th2 heterogeneity: `/app/analysis/results/th2_eqtl_heterogeneity.tsv`.
- Conditional GWAS: `/app/analysis/results/finngen_conditional_rs2283563_rs4787427.tsv` and `finngen_conditional_selection_history.tsv`.
- Structure interfaces: `/app/analysis/results/structure_interface_summary.tsv`, `structure_epitope_overlap.tsv`, and `structure_contact_residues.tsv`.
- Cutoff and occlusion validation: `/app/analysis/results/structure_overlap_cutoff_sensitivity.tsv` and `structure_ligand_epitope_occlusion.tsv`.
- Downloaded source extracts and structure files: `/app/analysis/data/`; execution logs: `/app/analysis/logs/`.

Principal scripts are `/app/analysis/scripts/analyze_gcst_replication.py`, `analyze_th2_nathan.py`, `analyze_all_il4r_eqtl_gcst.py`, `coloc_prior_sensitivity_gcst.py`, `ld_conditional.py`, `analyze_structure_interfaces.py`, and `validate_structure.py`. The report’s numerical values were taken from these saved outputs and logs.
