import os
import pandas as pd
from tqdm import tqdm

from openbabel import pybel
from rdkit import Chem
    # from rdkit.Chem import rdDetermineBonds
    # from rdkit.Chem import Draw
    # from rdkit.Chem import AllChem
from rdkit.Chem import Descriptors, rdMolDescriptors

from adjcoadd import settings
from django.core.management.base import BaseCommand, CommandError

from applib.logging.validation_log import Validation_Log
from dsample.models import Project, COADD_Compound
from dchem.models import Chem_Salt

from applib.mol.mol_standardize import SmiStandardizer_DB
from applib.mol.reg_coadd_compounds import get_Structure_Type_Smiles
from applib.mol.metal_xyz import xyz_to_mol
from applib.mol.smi import has_nonzero_z, has_3d_coords

#------------------------------------------------
class Command(BaseCommand):
    help = "Register COADD Structures"

    #-----------------------------------------------------------------------------------    
    def add_arguments(self, parser):
    #-----------------------------------------------------------------------------------    
        parser.add_argument("--xyz_folder",action="store",default=None, help="XYZ Folder")

        parser.add_argument("--upload",action="store_true",default=False, help="Upload Changes to Database")
        parser.add_argument("--overwrite",action="store_true",default=False, help="Overwrite Existing Records")
        parser.add_argument("--debug",action="store_true",default=False, help="Enable Debug Mode")
        
    #-----------------------------------------------------------------------------------    
    def _import_xyz(self, xyz_file, xyz_path, upload=False, overwrite=False):
    #-----------------------------------------------------------------------------------    
        if os.path.isfile(os.path.join(xyz_path, xyz_file)):
            cid = os.path.splitext(xyz_file)[0]  
            djCmpd = COADD_Compound.get(cid)
            
            print(f" ------------------------------------------------------------------------")
            print(f" [Import_XYZ] {djCmpd} from {xyz_path}")
            #print(f" [Import_XYZ] Reg_Smi: {djCmpd.reg_smiles} ")
            #print(f" [Import_XYZ] Std_Smi: {djCmpd.std_smiles} ")
            #print(f" [Import_XYZ] Processing {djCmpd} from {xyz_path}")
            
            xyz_mol =xyz_to_mol(os.path.join(xyz_path, xyz_file))
            
            if xyz_mol:
                print(f" [Import_XYZ] rMOL: { Chem.MolToSmiles(xyz_mol,isomericSmiles=True)} ")
            
                _smi = Chem.MolToSmiles(xyz_mol,isomericSmiles=True)
                _mf = rdMolDescriptors.CalcMolFormula(xyz_mol)
                djCmpd.std_smiles = _smi
                djCmpd.std_mw = Descriptors.MolWt(xyz_mol)   
                djCmpd.std_mf = _mf
                djCmpd.std_process = 'XYZ'
                djCmpd.smol = xyz_mol
            
                _MolType,_Metal,_IsMet = get_Structure_Type_Smiles(_smi,_mf)
                djCmpd.std_structure_type = _MolType
                djCmpd.std_metal = _Metal
                
                djCmpd.std_status = 'Valid'
                
                # print(f" [Import_XYZ] Std: {djCmpd.std_smiles} ")
                # print(f" [Import_XYZ] Std: {djCmpd.std_mf} {djCmpd.std_mw} ")
                print(f" [Import_XYZ] Std: {djCmpd.std_structure_type}  ")
                print(f" [Import_XYZ] Std: {djCmpd.std_metal} ")
                print(f" [Import_XYZ] Std: {djCmpd.std_status} ")
                # print(f" [Import_XYZ] Std: {has_nonzero_z(xyz_mol)} ")
                # print(f" [Import_XYZ] Std: {has_3d_coords(xyz_mol)} ")
                
                if upload:
                    djCmpd.save()
                    print(f" [Import_XYZ] Saved {djCmpd} to Database")
            else:
                djCmpd.std_status = 'Invalid'
                print(f" [Import_XYZ] Std: {djCmpd.std_structure_type}  ")
                print(f" [Import_XYZ] Std: {djCmpd.std_metal} ")
                print(f" [Import_XYZ] Std: {djCmpd.std_status} ")
        return(djCmpd.std_status)            

                                    
    #-----------------------------------------------------------------------------------    
    def handle(self, *args, **options):
    #-----------------------------------------------------------------------------------    
        
        if options['debug']:
            settings.DEBUG = True
            settings.LOGGING['loggers'][''] = {'handlers': ['console'],'level': 'DEBUG', }
        else:
            settings.DEBUG = False
            settings.LOGGING['loggers'][''] = {'handlers': ['console'],'level': 'INFO', }

        valLog = Validation_Log("Import_XYZ")

        if options["xyz_folder"] is not None:
            xyz_folder = options["xyz_folder"]
            print(f" [Import_XYZ] Importing XYZ Files from [{xyz_folder}]")
            
            xyz_files = [f for f in os.listdir(xyz_folder) if f.endswith('.xyz')]
            print(f" [Import_XYZ] Found {len(xyz_files)} XYZ files to process.")


            xyz_file = xyz_files[0]  # Just as an example, process the first file
            OutNumbers = {'Processed':0,'Valid':0,'Uploaded':0}
            
            for xyz_file in xyz_files:
                OutNumbers['Processed'] += 1
                _status = self._import_xyz(xyz_file, xyz_folder, upload=options['upload'], overwrite=options['overwrite'])
                if _status == 'Valid':
                    OutNumbers['Valid'] += 1
                    
            print(f" [Import_XYZ] : {OutNumbers}  ")