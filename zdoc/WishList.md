
# Wish list App


Add Documents for most Items : Organism, Cell, COADD_Compound, ABase_Compound, Biologic_Isoform 
 with document_type 

Split app_dictionary into app-based dictionary, dorganism, dbiologics, 
Add access permission for different app-groups : OrgDB, CastDB, MoleculeDB, BiologicDB 

On generating a new Organism, automatically generate a [Std] Assay entry

Calculated Fields in Extra Status Line

# To DO Data

Fix and expand BILN

Revise URL and their order - /dapp/model/create should be before /dapp/model/<str:pk> otherwise <str:pk> will use 'create' as pk

# To Fix

Reduce Process_Progress init to (self, request, progress_cb=None, progress_key=None, progress_timeout=None)

def __init__(self, request, dirname=None, file_list=None, appuser=None,
                 progress_cb=None, progress_key=None, progress_timeout=None):

Create Screen Run revisit the create model, and on finish could the List be refreshed

Project detail view - display nC, nS, nB 
Compound list - display nB 

# To Fix Data

## Update dsample.abase_compound.rmol

UPDATE dsample.abase_compound
SET rmol = mol_from_ctab(reg_molfile::cstring)
WHERE reg_molfile IS NOT NULL or reg_molfile <> '';

## Update dsample.coadd_compound.smol

UPDATE dsample.coadd_compound
SET smol = mol_from_smiles(std_smiles::cstring)
WHERE std_smiles <> '' and (std_status = 'Valid' or std_status = 'Mixture');

## Update Control MotherPlates

CNTRL_MIC_VCF_001 -> CNTRL_MIC_VA02_CA23_FI02
CNTRL_CC50_T_001 -> CNTRL_CC50_TA23
CNTRL_HC50_M_001 -> CNTRL_HC50_MA23


Update dplate.testplate
set motherplate_ids[2] = 'CNTRL_MIC_VA02_CA23_FI02'
where motherplate_ids[2] = 'CNTRL_MIC_VCF_001'

Update dplate.testplate
set motherplate_ids[2] = 'CNTRL_CC50_TA23'
where motherplate_ids[2] = 'CNTRL_CC50_T_001'

Update dplate.testplate
set motherplate_ids[2] = 'CNTRL_HC50_MA23'
where motherplate_ids[2] = 'CNTRL_HC50_M_001'

## Fix CmpBatches - MasterWell 
MCC_007364_002 -> MCC_007364.001 
MCC_007252_001 ->  MCC_002793.003
'MCC_007364_002' = Any(cmpbatch_lst)

Update dplate.testwell, dplate.masterwell, dscreen.assaydata_cc50/hc50/mic, dsummary.sum_cmpbatch _dr/sc
set cmpbatch_lst[1] = 'MCC_007364.001', cmpbatch_id = 'MCC_007364.001'
where cmpbatch_lst[1] = 'MCC_007364_002'

Update dplate.testwell, dplate.masterwell, dscreen.assaydata_cc50/hc50/mic, dsummary.sum_cmpbatch _dr/sc
set cmpbatch_lst[1] = 'MCC_002793.003', cmpbatch_id = 'MCC_002793.003'
where cmpbatch_lst[1] = 'MCC_007252_001'

