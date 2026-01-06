# -*- coding: mbcs -*-
#
# Abaqus/CAE Release 2024 replay file
# Internal Version: 2023_09_21-20.55.25 RELr426 190762
# Run by 14805 on Tue Nov 25 13:50:24 2025
#

# from driverUtils import executeOnCaeGraphicsStartup
# executeOnCaeGraphicsStartup()
#: Executing "onCaeGraphicsStartup()" in the site directory ...
from abaqus import *
from abaqusConstants import *
session.Viewport(name='Viewport: 1', origin=(0.963679, 0.965323), 
    width=141.854, height=95.7601)
session.viewports['Viewport: 1'].makeCurrent()
from driverUtils import executeOnCaeStartup
executeOnCaeStartup()
execfile('calc_abaqus.py', __main__.__dict__)
#: >> [Abaqus] Script started...
#: >> [Abaqus] Params loaded successfully.
#: >> [Abaqus] Dose = 2.2
#: >> [Abaqus] Type = POLY
#: >> [Success] Data Found in DB!
#:    - PROP    = 22500000000000.0
#:    - INCLUSF = 0.170617982
#:    - TMAX    = 350.0
#: The model "MYMODEL" has been created.
#: The part "TESS" has been imported from the input file.
#: WARNING: 993 unique equation definitions will have to be created in order to import the model. This may take a significant amount of time  ... 
#:     completed equation number 150 
#:     completed equation number 300 
#:     completed equation number 450 
#:     completed equation number 600 
#:     completed equation number 750 
#:     completed equation number 900 
#: The model "MYMODEL" has been imported from an input file. 
#: Please scroll up to check for error and warning messages.
#: --------------------------------
#: >> [Logic] Modifying Fortran source: umat\POROPROPS.for
#: [350.0, 350.0, 350.0] 0.08 [70000.0, 70000.0, 70000.0]
#: >> [Fortran] Updated INCLUSF to 1.70617982D-01
#: material changed!
#: C:\BaiduSyncdisk\Al-alloy-irradiation\Total_Software>call "C:\VS2019\VC\Auxiliary\Build\vcvarsamd64_x86.bat" 
#: **********************************************************************
#: ** Visual Studio 2019 Developer Command Prompt v16.4.27
#: ** Copyright (c) 2019 Microsoft Corporation
#: **********************************************************************
#: [vcvarsall.bat] Environment initialized for: 'x64_x86'
#: 
#: Intel(R) Trace Analyzer and Collector 2020 Update 3 for Windows* OS for Intel(R) 64 applications
#: Copyright (C) 1996-2020 Intel Corporation. All rights reserved.
#: 
#: 
#: Intel(R) MPI Library 2019 Update 9 for Windows* Target Build Environment for Intel(R) 64 applications
#: Copyright 2007-2020 Intel Corporation.
#: 
#: Copyright (C) 1985-2019 Intel Corporation. All rights reserved.
#: Intel(R) Compiler 19.1 Update 3 (package 311)
#: 
#: **********************************************************************
#: ** Visual Studio 2019 Developer Command Prompt v16.4.27
#: ** Copyright (c) 2019 Microsoft Corporation
#: **********************************************************************
#: [vcvarsall.bat] Environment initialized for: 'x64'
#: Running a single Abaqus job with initial parameters...
#: Model: C:/BaiduSyncdisk/Al-alloy-irradiation/Total_Software/result/POLY2.2/Job-1.odb
#: Number of Assemblies:         1
#: Number of Assembly instances: 0
#: Number of Part instances:     1
#: Number of Meshes:             2
#: Number of Element Sets:       12
#: Number of Node Sets:          1376
#: Number of Steps:              1
#: Processing Step: Step-1, Total Frames: 187
#: Success: Results saved to: result.csv
#: successfully ES!
#: successfully plot!
#: >> [Abaqus] Calculation Finished!
#: --------------------------------
print('RT script done')
#: RT script done
