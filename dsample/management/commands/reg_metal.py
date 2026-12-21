import os
import pandas as pd
from tqdm import tqdm

from rdkit.Chem import Descriptors, rdMolDescriptors

from adjcoadd import settings
from django.core.management.base import BaseCommand, CommandError

from applib.logging.validation_log import Validation_Log
from dsample.models import Project, COADD_Compound
from dchem.models import Chem_Salt

from applib.mol.mol_standardize import SmiStandardizer_DB
from applib.mol.metal_smi import check_complex
from applib.mol.reg_coadd_compounds import get_Structure_Type_Smiles
from applib.mol.smi import has_nonzero_z, has_3d_coords

#------------------------------------------------
class Command(BaseCommand):
    help = "Register COADD MetalComplex"

    def add_arguments(self, parser):
        parser.add_argument("--01_std",action="store_true",default=False, help="Reg->Std_Smiles")
        parser.add_argument("--02_chk",action="store_true",default=False, help="Check Reg/Std MW/MF")
        parser.add_argument("--03_upd",action="store_true",default=False, help="Update Std_Smiles->Std_Smiles")
        parser.add_argument("--09_reg",action="store_true",default=False, help="Register Std_Smiles->StructureID")
        parser.add_argument("--upload",action="store_true",default=False, help="Upload Changes to Database")
        parser.add_argument("--overwrite",action="store_true",default=False, help="Overwrite Existing Records")
        parser.add_argument("--debug",action="store_true",default=False, help="Enable Debug Mode")

    def handle(self, *args, **options):
        
        if options['debug']:
            settings.DEBUG = True
            settings.LOGGING['loggers'][''] = {'handlers': ['console'],'level': 'DEBUG', }
        else:
            settings.DEBUG = False
            settings.LOGGING['loggers'][''] = {'handlers': ['console'],'level': 'INFO', }

        valLog = Validation_Log("Upload_Project")

        #----------------------------------------
        # reg_smiles -> std_smiles
        #----------------------------------------
        nCmpd = 0
        if options["01_std"]:

            qryCmpd = COADD_Compound.objects.filter(std_status='Metal').exclude(reg_smiles='')
            nCmpd = qryCmpd.count()
            print(f" [RegMetal] 01Std [{nCmpd} not Validated Metal Complexes (std_status='Metal')] [RegSmiles: {from_reg} | Upload: {options['upload']} | Overwrite: {options['overwrite']}")
            from_reg = True
            
        elif options["02_chk"]:    
            #qryCmpd = COADD_Compound.objects.filter(std_status='Check',std_process='StdMetal').exclude(std_metal='').exclude(std_smiles='')
            qryCmpd = COADD_Compound.objects.filter(std_status='Check',std_process='StdMetal').exclude(std_smiles='')
            nCmpd = qryCmpd.count()
            from_reg = True
            print(f" [RegMetal] 02Chk [{nCmpd} to Check (std_status='Check')] [RegSmiles: {from_reg} | Upload: {options['upload']} | Overwrite: {options['overwrite']}")
            
        # elif options["03_upd"]:    
        #     qryCmpd = COADD_Compound.objects.filter(std_status='Changed').exlude(std_metal='').exclude(std_smiles='')
        #     nCmpd = qryCmpd.count()
        #     print(f" [RegMetal] 01Std [{nCmpd} not Validated Metal Complexes (std_status='Changed')] [RegSmiles: {from_reg} | Upload: {options['upload']} | Overwrite: {options['overwrite']}")
            
        if nCmpd > 0:    
            OutNumbers = {'Processed':0,'Valid':0,'Invalid':0,'Check':0}            
            for djCmpd in tqdm(qryCmpd.iterator(), total=nCmpd, desc="Processing Compounds"):
                if from_reg:
                    _res= check_complex(djCmpd.reg_smiles)
                else:        
                    _res= check_complex(djCmpd.std_smiles)
                    
                OutNumbers['Processed'] += 1
                if _res['status'] == 'VALID':
                    djCmpd.std_status = 'Valid'
                    djCmpd.std_smiles = _res['smiles']
                    djCmpd.std_mw = Descriptors.MolWt(_res["mol"])   
                    djCmpd.std_mf = rdMolDescriptors.CalcMolFormula(_res["mol"])
                    djCmpd.std_process = 'StdMetal'
                    djCmpd.smol = _res["mol"]
                    OutNumbers['Valid'] += 1
                    _MolType,_Metal,_IsMet = get_Structure_Type_Smiles(_res['smiles'],djCmpd.std_mf)
                    djCmpd.std_structure_type = _MolType
                    djCmpd.std_metal = _Metal
                
                    #print(f" [RegMetal] 01Std [{djCmpd}] [{_res['status']}] [{_MolType}] [{_Metal}] ")
                else:
                    if _res['status'] == 'INVALID':
                        djCmpd.std_status = 'Invalid'
                        djCmpd.std_process = 'StdMetal'
                        djCmpd.std_issues = ';'.join(_res['problems'])[:250]
                        OutNumbers['Invalid'] += 1
                    elif _res['status'] == 'CHECK':
                        djCmpd.std_status = 'Check'
                        djCmpd.std_process = 'StdMetal'
                        djCmpd.std_issues = ';'.join(_res['problems'])[:250]
                        OutNumbers['Check'] += 1

                    #print(f" [RegMetal] 01Std [{djCmpd}] [{_res['status']}] [{_res['problems']}] ")
                
                if options["upload"]:
                    djCmpd.save()
                    #print(f" [RegMetal] Saved {djCmpd} to Database")

            print(f" [RegMetal] OutNumbers {OutNumbers}")
