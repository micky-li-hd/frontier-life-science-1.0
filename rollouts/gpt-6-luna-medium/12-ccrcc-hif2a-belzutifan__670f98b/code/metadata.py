from Bio.PDB.MMCIF2Dict import MMCIF2Dict
d=MMCIF2Dict('analysis/7W80.cif')
for k in ['_exptl.method','_refine.ls_d_res_high','_entity_src_gen.entity_id','_entity_src_gen.pdbx_gene_src_scientific_name','_struct_ref.pdbx_db_accession','_chem_comp.id','_chem_comp.pdbx_synonyms']:
 v=d[k]
 if k.startswith('_chem_comp.'): v=[x for x in v if x in ['72Q','Belzutifan']]
 print(k,v)
