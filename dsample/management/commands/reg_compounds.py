import os
import pandas as pd
from tqdm import tqdm

from adjcoadd import settings
from django.core.management.base import BaseCommand, CommandError

from applib.logging.validation_log import Validation_Log
from dsample.models import Project, COADD_Compound
from dchem.models import Chem_Salt

from applib.mol.mol_standardize import SmiStandardizer_DB
from applib.mol.reg_coadd_compounds import standardize_coadd, checkissues_coadd, regstructure_coadd

#------------------------------------------------
class Command(BaseCommand):
    help = "Register COADD Structures"

    def add_arguments(self, parser):
        parser.add_argument("--01_std",action="store_true",default=False, help="Reg->Std_Smiles")
        parser.add_argument("--02_chk",action="store_true",default=False, help="Check Reg/Std MW/MF")
        parser.add_argument("--03_upd",action="store_true",default=False, help="Update Std MW/MF")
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
        if options["01_std"]:
            emptyCmpd = COADD_Compound.objects.filter(reg_smiles='')
            print(f" [RegCompounds] 01Std - {emptyCmpd.count()} no Reg_Smiles ")

            validCmpd = COADD_Compound.objects.filter(std_status='Valid')
            print(f" [RegCompounds] 01Std - {validCmpd.count()} already Valid Structures ")
            
            emptyCmpd = COADD_Compound.objects.filter(std_status='Changed')
            print(f" [RegCompounds] 01Std - {emptyCmpd.count()} Changed ")

            # emptyCmpd = COADD_Compound.objects.filter(std_smiles='')
            # print(f" [RegCompounds] 01Std [{emptyCmpd.count()} no SMILES] ")

            qryCmpd = COADD_Compound.objects.all().exclude(std_status='Valid').exclude(reg_smiles='')
            nCmpd = qryCmpd.count()
            print(f" [RegCompounds] 01Std - {nCmpd} not Validated SMILES] [Upload: {options['upload']} | Overwrite: {options['overwrite']}")
            
            # Declare MolStandardizer with Salt/Ion/Solvent definition from Database
            MolStd = SmiStandardizer_DB(chemdb=Chem_Salt) 
            
            outNumbers = {}            
            # for djCmpd in tqdm(qryCmpd.iterator(), total=nCmpd, desc="Processing Compounds"):
            #     standardize_coadd(djCmpd,MolStd,outNumbers,upload=options['upload'],overwrite=options['overwrite'])
                
            print(f" [RegCompounds] 01Std [{outNumbers}]")

        #----------------------------------------
        # check reg_mw/mf <-> std_mw/mf
        #----------------------------------------
        elif options["02_chk"]:
            qryCmpd = COADD_Compound.objects.all()
            
            nCmpd = qryCmpd.count()
            print(f" [RegCompounds] 02Chk [{nCmpd} All] [Upload: {options['upload']} | Overwrite: {options['overwrite']}")
                        
            outNumbers = {}            
            for djCmpd in tqdm(qryCmpd.iterator(), total=nCmpd, desc="Processing Compounds"):
                checkissues_coadd(djCmpd,outNumbers,upload=options['upload'],overwrite=options['overwrite'])
                
            print(f" [RegCompounds] 02Chk [{outNumbers}]")

        #----------------------------------------
        # update std_mw/mf with changed std_smiles
        #----------------------------------------
        elif options["03_upd"]:
            qryCmpd = COADD_Compound.objects.filter(std_status='Changed') 
            
            nCmpd = qryCmpd.count()
            print(f" [RegCompounds] 03Upd [{nCmpd} Changed] [Upload: {options['upload']} | Overwrite: {options['overwrite']}")
                        
            outNumbers = {}            
            # for djCmpd in tqdm(qryCmpd.iterator(), total=nCmpd, desc="Processing Compounds"):
            #     checkissues_coadd(djCmpd,outNumbers,upload=options['upload'],overwrite=options['overwrite'])
                
            print(f" [RegCompounds] 03Upd [{outNumbers}]")
            
        #----------------------------------------
        # Register Structure from std_smiles
        #----------------------------------------
        elif options["09_reg"]:
            qryCmpd = COADD_Compound.objects.filter(std_status='Valid') 
            
            nCmpd = qryCmpd.count()
            print(f" [RegCompounds] 09Reg [{nCmpd} Valid] [Upload: {options['upload']} | Overwrite: {options['overwrite']}")
                        
            outNumbers = {}            
            for djCmpd in tqdm(qryCmpd.iterator(), total=nCmpd, desc="Processing Compounds"):
                regstructure_coadd(djCmpd,outNumbers,upload=options['upload'],overwrite=options['overwrite'])
                
            print(f" [RegCompounds] 09Reg [{outNumbers}]")
