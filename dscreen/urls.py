from django.conf import settings
from django.conf.urls.static import static
from django.urls import path, include, re_path

from dscreen.views import  (ScreenRun_ListView,ScreenRun_CreateView,ScreenRun_DetailView,ScreenRun_UpdateView, ScreenRun_RemoveView, ScreenRun_ReportView,                         
                            # ScreenRun_CreateView, ScreenRun_UpdateView, 
                            Assay_ListView, Assay_CreateView, Assay_UpdateView,
                            # Assay_ListView,Assay_DetailView,Assay_CreateView, Assay_UpdateView, Assay_RemoveView,
                            AssayData_MIC_ListView, AssayData_CC50_ListView, AssayData_HC50_ListView,
                    ) 
from dscreen.process_views import (Load_Readouts_ProcessView, Load_TestplateList_ProcessView, Load_Motherplates_ProcessView,
                                   Gen_Motherplates_PSR_ProcessView, Gen_Motherplates_HCR_ProcessView,
                                   Load_Sequences_ProcessView)
from applib.process.process_forms import Process_DownloadView

urlpatterns = [
    # ScreenRun 
    # path('screenrun_card', ScreenRun_CardView.as_view(), name="screenrun_card"),
    path('screenrun/list', ScreenRun_ListView.as_view(), name="screenrun_list"),
    path('screenrun/create', ScreenRun_CreateView, name="screenrun_create"),
    path('screenrun/<str:pk>', ScreenRun_DetailView, name="screenrun_detail"),
    
    path('screenrun/update/<str:pk>', ScreenRun_UpdateView, name="screenrun_update"),
    path('screenrun/delete/<str:pk>', ScreenRun_RemoveView.as_view(), name="screenrun_delete"),

    path('screenrun/load_readouts/<str:pk>', Load_Readouts_ProcessView.as_view(), name='load_readouts'),
    path('screenrun/load_sequences/<str:pk>', Load_Sequences_ProcessView.as_view(), name='load_sequences'),
    path('screenrun/gen_motherplates_psr/<str:pk>', Gen_Motherplates_PSR_ProcessView.as_view(), name='gen_motherplates_psr'),
    path('screenrun/gen_motherplates_hcr/<str:pk>', Gen_Motherplates_HCR_ProcessView.as_view(), name='gen_motherplates_hcr'),

    path('screenrun/load_motherplates/<str:pk>', Load_Motherplates_ProcessView.as_view(), name='load_motherplates'),
    path('screenrun/load_testplatelist/<str:pk>', Load_TestplateList_ProcessView.as_view(), name='load_testplatelist'),
    path('screenrun/report/<str:pk>', ScreenRun_ReportView, name="screenrun_report"),



    path('process/download/<str:filename>', Process_DownloadView, name="process_download"),

    path('assay/list', Assay_ListView.as_view(), name="assay_list"),
    # path('screenrun/<str:pk>', Assay_DetailView, name="assay_detail"),
    path('createAssay/', Assay_CreateView, name="assay_create"),
    path('updateAssay/<str:pk>', Assay_UpdateView, name="assay_update"),
    # path('deleteAssay/<str:pk>', Assay_RemoveView.as_view(), name="sassay_delete"),

    path('assaydata_mic_list', AssayData_MIC_ListView.as_view(), name="assaydata_mic_list"),
    path('assaydata_cc50_list', AssayData_CC50_ListView.as_view(), name="assaydata_cc50_list"),
    path('assaydata_hc50_list', AssayData_HC50_ListView.as_view(), name="assaydata_hc50_list"),
]

