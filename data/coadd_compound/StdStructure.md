# Standardize Structures/Compounds

## Std Fields

[dsample.coadd_compound]
    std_smiles          Smiles with Salt (if explicit), Mixtures (if std_nfrag <=3 )
    smol
    std_mf
    std_mw
    std_nfrag
    std_process
    std_status
        Valid - To Reg/StructureID                      SMOL    Registered
        Metall - Metal Complex                          SMOL    to be Registered
        Changed - Changed Std_Smiles                    SMOL    to be Registered
        Sequence - Structure provided as AA-Sequence    SMOL    to be Registered as FastA or SMILES
        Polymer - Structure as Polymers                 -
        Isomers - Mixtures or Undefined Isomers         SMOL    to be Registered as Single and Mixture 
        Mixture - Mixture of different compounds        -       Needs Checking if Isomers/Salt/
        Invalid - Wrong Reg/Std_Smiles                  -
        Name - Compound Name in reg_structure or compound_name
        Empty - No Information about structure          -
    std_issues
    std_structure_type  
    std_ion
    std_metal
    std_solvent
    std_mw_extra
    std_smiles_extra

[dsample.cmpbatch]
    structure_id    FK to [dchem.chem_structure] of Parent Structure (no Salt) 
    salt_code       Salt code based on [dchem_chem_salt]
    structure_type
    mw_extra
    smiles_extra
    full_mw
    full_mf



### Check dchem.chem_structure for 'unused' structures

<Schema> <Table>
dsample	cmpbatch
dsample	abase_compound
dsummary	sum_structure
dsummary	sum_structure_dr
dsummary	sum_structure_sc
dchem	chem_structure
dchem	conformer


select structure_id 
 from dchem.chem_structure s
 left join dsample.cmpbatch c on s.structure_id = c.structure_id 
 left join dsample.abase_compound a on s.structure_id = a.structure_id 
where c.structure_id is Null
  And a.structure_id is Null

 
select count(*) nStructures,
       count(s.structure_id ) FILTER (WHERE c.structure_id IS NULL) no_CmpBatch,

 from dchem.chem_structure s
 left join dsample.cmpbatch c on s.structure_id = c.structure_id 