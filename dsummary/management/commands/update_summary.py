import os
import pandas as pd
from tqdm import tqdm

from adjcoadd import settings
from django.core.management.base import BaseCommand, CommandError

from applib.logging.validation_log import Validation_Log
from djCode.adjCOADD.dplate.models import TestWell
from dsample.models import Project, COADD_Compound
from dchem.models import Chem_Salt

from applib.mol.mol_standardize import SmiStandardizer_DB
from applib.mol.reg_coadd_compounds import standardize_coadd, checkissues_coadd, regstructure_coadd



#------------------------------------------------
class Command(BaseCommand):
    help = "Update COADD Summary Table"

    def add_arguments(self, parser):
        parser.add_argument("--compounds",action="store_true",default=False, help="Update Compound Summary")
        parser.add_argument("--structures",action="store_true",default=False, help="Update Structure Summary")

        parser.add_argument("--inhibition",action="store_true",default=False, help="Update Inhibition Summary")
        parser.add_argument("--dosereponse",action="store_true",default=False, help="Update Dose-Response Summary")

        parser.add_argument("--upload",action="store_true",default=False, help="Upload Changes to Database")
        parser.add_argument("--overwrite",action="store_true",default=False, help="Overwrite Existing Records")
        parser.add_argument("--debug",action="store_true",default=False, help="Enable Debug Mode")

        parser.add_argument("--test",action="store",type=int,default=0, help="Number of test compounds to process")

    #----------------------------------------------------------------
    def _sum_compound_inhibition(self, test=0, upload=False, delete=True):
    #----------------------------------------------------------------
        if int(test) > 0:
            twCmp = TestWell.objects.filter(plate_id__result_type = 'Inhibition').values_list('cmpbatch_lst').distinct()[:int(test)]
        else:
            twCmp = TestWell.objects.filter(plate_id__result_type = 'Inhibition').values_list('cmpbatch_lst').distinct()

        print(f" [Sum CmpBatch Inhib] TestWell: {twCmp.count()}  ")
        # 001 - Changing from MCC_NNNNNN_BBB to MCC_NNNNNN:BBB


    def handle(self, *args, **options):
        
        if options['debug']:
            settings.DEBUG = True
            settings.LOGGING['loggers'][''] = {'handlers': ['console'],'level': 'DEBUG', }
        else:
            settings.DEBUG = False
            settings.LOGGING['loggers'][''] = {'handlers': ['console'],'level': 'INFO', }

        valLog = Validation_Log("Upload_Project")

        #----------------------------------------
        # Update Compound Summary
        #----------------------------------------
        if options["compounds"]:

            if options["inhibition"]:
                self._sum_compound_inhibition(test=options["test"], upload=options["upload"], delete=options["delete"])

        #----------------------------------------
        # Update Structure Summary
        #----------------------------------------
        # elif options["structures"]:
        #     qryCmpd = COADD_Compound.objects.all()
