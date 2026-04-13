# -*- coding: mbcs -*-
#
# Abaqus/Viewer Release 2024 replay file
# Internal Version: 2023_09_21-20.55.25 RELr426 190762
# Run by 14805 on Thu Mar 26 21:44:20 2026
#

# from driverUtils import executeOnCaeGraphicsStartup
# executeOnCaeGraphicsStartup()
#: Executing "onCaeGraphicsStartup()" in the site directory ...
from abaqus import *
from abaqusConstants import *
session.Viewport(name='Viewport: 1', origin=(0.0, 0.0), width=226.464553833008, 
    height=125.105895996094)
session.viewports['Viewport: 1'].makeCurrent()
session.viewports['Viewport: 1'].maximize()
from viewerModules import *
from driverUtils import executeOnCaeStartup
executeOnCaeStartup()
o1 = session.openOdb(
    name='C:/BaiduSyncdisk/Al-alloy-irradiation/Total_Software/result/CT0.0/Job-2.odb')
session.viewports['Viewport: 1'].setValues(displayedObject=o1)
#: Model: C:/BaiduSyncdisk/Al-alloy-irradiation/Total_Software/result/CT0.0/Job-2.odb
#: Number of Assemblies:         1
#: Number of Assembly instances: 0
#: Number of Part instances:     2
#: Number of Meshes:             2
#: Number of Element Sets:       5
#: Number of Node Sets:          9
#: Number of Steps:              1
session.viewports['Viewport: 1'].odbDisplay.display.setValues(plotState=(
    CONTOURS_ON_DEF, ))
session.viewports['Viewport: 1'].view.setValues(nearPlane=49.0201, 
    farPlane=79.0442, width=3.61146, height=1.82662, viewOffsetX=-2.44017, 
    viewOffsetY=-0.570133)
session.viewports['Viewport: 1'].view.setValues(nearPlane=54.488, 
    farPlane=76.211, width=4.01429, height=2.03037, cameraPosition=(16.9433, 
    26.2612, 57.5405), cameraUpVector=(-0.147929, 0.717995, -0.680147), 
    cameraTarget=(2.12976, -0.398045, 1.23812), viewOffsetX=-2.71236, 
    viewOffsetY=-0.633727)
#: The selected probe values were written to file "C:/BaiduSyncdisk/Al-alloy-irradiation/Total_Software/result/CT0.0/abaqus.rpt".
#: 
#: Node: CT-SPECIMEN-1.58227
#:                                         1             2             3        Magnitude
#: Base coordinates:                  2.00909e-01,  0.00000e+00,  4.00000e+00,      -      
#: Scale:                             1.00000e+00,  1.00000e+00,  1.00000e+00,      -      
#: Deformed coordinates (unscaled):   2.00909e-01,  0.00000e+00,  4.00000e+00,      -      
#: Deformed coordinates (scaled):     2.00909e-01,  0.00000e+00,  4.00000e+00,      -      
#: Displacement (unscaled):           0.00000e+00,  0.00000e+00,  0.00000e+00,  0.00000e+00
#: 
#: Node: CT-SPECIMEN-1.58230
#:                                         1             2             3        Magnitude
#: Base coordinates:                  4.01818e-01,  0.00000e+00,  4.00000e+00,      -      
#: Scale:                             1.00000e+00,  1.00000e+00,  1.00000e+00,      -      
#: Deformed coordinates (unscaled):   4.01818e-01,  0.00000e+00,  4.00000e+00,      -      
#: Deformed coordinates (scaled):     4.01818e-01,  0.00000e+00,  4.00000e+00,      -      
#: Displacement (unscaled):           0.00000e+00,  0.00000e+00,  0.00000e+00,  0.00000e+00
#: 
#: Nodes for distance: CT-SPECIMEN-1.58227, CT-SPECIMEN-1.58230
#:                                        1             2             3        Magnitude
#: Base distance:                     2.00909e-01,  0.00000e+00,  0.00000e+00,  2.00909e-01
#: Scale:                             1.00000e+00,  1.00000e+00,  1.00000e+00,      -      
#: Deformed distance (unscaled):      2.00909e-01,  0.00000e+00,  0.00000e+00,  2.00909e-01
#: Deformed distance (scaled):        2.00909e-01,  0.00000e+00,  0.00000e+00,  2.00909e-01
#: Relative displacement (unscaled):  0.00000e+00,  0.00000e+00,  0.00000e+00,  0.00000e+00
session.viewports['Viewport: 1'].view.setValues(nearPlane=53.6847, 
    farPlane=77.0143, width=9.55224, height=4.4761, viewOffsetX=-1.83336, 
    viewOffsetY=-1.06789)
session.viewports['Viewport: 1'].view.setValues(nearPlane=53.6094, 
    farPlane=77.0895, width=9.53885, height=4.46983, viewOffsetX=-1.9844, 
    viewOffsetY=0.641529)
session.viewports['Viewport: 1'].view.setValues(nearPlane=50.3069, 
    farPlane=79.1521, width=8.95123, height=4.19448, cameraPosition=(20.3258, 
    46.5639, -40.3546), cameraUpVector=(-0.393055, -0.758624, -0.519613), 
    cameraTarget=(2.23012, 0.205587, -0.0610578), viewOffsetX=-1.86216, 
    viewOffsetY=0.602009)
session.viewports['Viewport: 1'].view.setValues(nearPlane=46.5015, 
    farPlane=82.9576, width=34.6456, height=16.2346, viewOffsetX=-1.57109, 
    viewOffsetY=0.454423)
session.viewports['Viewport: 1'].view.setValues(nearPlane=49.2155, 
    farPlane=80.7888, width=36.6677, height=17.1822, cameraPosition=(1.56716, 
    65.0145, 0.257507), cameraUpVector=(-0.131272, -0.336009, -0.932666), 
    cameraTarget=(2.10134, 0.984674, 0.36519), viewOffsetX=-1.66279, 
    viewOffsetY=0.480945)
session.viewports['Viewport: 1'].view.setValues(session.views['Back'])
session.viewports['Viewport: 1'].view.setValues(session.views['Top'])
leaf = dgo.LeafFromElementSets(elementSets=(
    "CT-SPECIMEN-1.COHESIVESEAM-1-ELEMENTS", ))
session.viewports['Viewport: 1'].odbDisplay.displayGroup.replace(leaf=leaf)
session.viewports['Viewport: 1'].view.setValues(nearPlane=50.5889, 
    farPlane=71.5077, width=22.1987, height=10.4021, viewOffsetX=4.41471, 
    viewOffsetY=-0.734057)
session.viewports['Viewport: 1'].odbDisplay.setPrimaryVariable(
    variableLabel='SDEG', outputPosition=INTEGRATION_POINT, )
session.viewports['Viewport: 1'].view.setValues(nearPlane=51.1527, 
    farPlane=70.9438, width=19.5, height=9.13753, viewOffsetX=4.41158, 
    viewOffsetY=-0.392445)
session.viewports['Viewport: 1'].view.setValues(session.views['Top'])
session.viewports['Viewport: 1'].view.setValues(session.views['Left'])
session.viewports['Viewport: 1'].view.setValues(session.views['Bottom'])
session.viewports['Viewport: 1'].view.setValues(nearPlane=29.0119, 
    farPlane=48.1586, width=16.3727, height=7.67213, viewOffsetX=0.0659123, 
    viewOffsetY=-0.541407)
session.viewports[session.currentViewportName].odbDisplay.setFrame(
    step='Step-1', frame=10)
session.viewports['Viewport: 1'].view.setValues(nearPlane=29.3023, 
    farPlane=47.8681, width=16.5366, height=7.74893, viewOffsetX=0.0665721, 
    viewOffsetY=-0.546827)
session.viewports[session.currentViewportName].odbDisplay.setFrame(
    step='Step-1', frame=16)
session.viewports[session.currentViewportName].odbDisplay.setFrame(
    step='Step-1', frame=18)
session.viewports[session.currentViewportName].odbDisplay.setFrame(
    step='Step-1', frame=23)
session.viewports[session.currentViewportName].odbDisplay.setFrame(
    step='Step-1', frame=35)
session.viewports[session.currentViewportName].odbDisplay.setFrame(
    step='Step-1', frame=35)
session.viewports[session.currentViewportName].odbDisplay.setFrame(
    step='Step-1', frame=0)
session.viewports[session.currentViewportName].odbDisplay.setFrame(
    step='Step-1', frame=35)
leaf = dgo.LeafFromElementSets(elementSets=(" ALL ELEMENTS", ))
session.viewports['Viewport: 1'].odbDisplay.displayGroup.replace(leaf=leaf)
session.viewports['Viewport: 1'].odbDisplay.display.setValues(plotState=(
    UNDEFORMED, ))
session.viewports['Viewport: 1'].view.setValues(session.views['Iso'])
session.viewports['Viewport: 1'].view.setValues(nearPlane=47.614, 
    farPlane=79.9288, width=47.6649, height=22.3354, cameraPosition=(10.1846, 
    20.2237, 59.6914), cameraUpVector=(-0.419503, 0.727951, -0.542315))
session.viewports['Viewport: 1'].view.setValues(nearPlane=45.2523, 
    farPlane=81.5079, width=45.3007, height=21.2275, cameraPosition=(-32.528, 
    9.68654, 53.2698), cameraUpVector=(0.159296, 0.872481, -0.461955), 
    cameraTarget=(1.21847, -0.33144, -0.218002))
session.viewports['Viewport: 1'].view.setValues(nearPlane=49.5634, 
    farPlane=77.1968, width=19.4474, height=9.11291, viewOffsetX=1.64306, 
    viewOffsetY=-0.346985)
session.viewports['Viewport: 1'].view.setValues(nearPlane=50.7552, 
    farPlane=76.7032, width=19.9151, height=9.33204, cameraPosition=(-24.7203, 
    12.5688, 57.1968), cameraUpVector=(0.226881, 0.858273, -0.460317), 
    cameraTarget=(1.06179, -0.0735208, -0.0358937), viewOffsetX=1.68257, 
    viewOffsetY=-0.355329)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucency=ON)
session.viewports['Viewport: 1'].view.setValues(nearPlane=50.6962, 
    farPlane=76.7622, width=19.892, height=9.32122, cameraPosition=(-24.8022, 
    12.172, 57.2475), cameraUpVector=(0.0636751, 0.845031, -0.530913), 
    cameraTarget=(0.979847, -0.470363, 0.0148527), viewOffsetX=1.68062, 
    viewOffsetY=-0.354916)
session.viewports['Viewport: 1'].view.setValues(nearPlane=56.833, 
    farPlane=72.747, width=22.2999, height=10.4496, cameraPosition=(-2.21857, 
    1.74418, 64.7137), cameraUpVector=(-0.0597466, 0.929017, -0.365182), 
    cameraTarget=(0.693135, -0.225814, 0.778131), viewOffsetX=1.88406, 
    viewOffsetY=-0.397879)
session.viewports['Viewport: 1'].view.setValues(nearPlane=56.4736, 
    farPlane=73.1063, width=22.159, height=10.3835, cameraPosition=(-2.19477, 
    1.88982, 64.7103), cameraUpVector=(0.00351727, 0.932019, -0.362393), 
    cameraTarget=(0.716939, -0.0801753, 0.774728), viewOffsetX=1.87215, 
    viewOffsetY=-0.395363)
session.viewports['Viewport: 1'].view.setValues(nearPlane=54.1305, 
    farPlane=74.5952, width=21.2396, height=9.95271, cameraPosition=(-12.9157, 
    3.40351, 62.8737), cameraUpVector=(0.0673015, 0.923252, -0.378254), 
    cameraTarget=(0.641298, -0.0661763, 0.389462), viewOffsetX=1.79447, 
    viewOffsetY=-0.378959)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucency=OFF)
session.viewports['Viewport: 1'].view.setValues(nearPlane=55.7849, 
    farPlane=72.9406, width=11.0822, height=5.19305, viewOffsetX=1.93079, 
    viewOffsetY=0.0480905)
session.viewports['Viewport: 1'].view.setValues(nearPlane=55.8899, 
    farPlane=72.8356, width=11.1031, height=5.20283, viewOffsetX=1.68411, 
    viewOffsetY=0.039226)
session.viewports['Viewport: 1'].view.setValues(nearPlane=51.878, 
    farPlane=76.8476, width=36.6405, height=17.1695, viewOffsetX=1.49558, 
    viewOffsetY=-2.16753)
session.viewports['Viewport: 1'].view.setValues(nearPlane=51.8313, 
    farPlane=76.8942, width=36.6076, height=17.154, viewOffsetX=2.9385, 
    viewOffsetY=1.70219)
session.viewports['Viewport: 1'].view.setValues(nearPlane=51.5532, 
    farPlane=77.5974, width=36.4112, height=17.062, cameraPosition=(-11.7929, 
    7.88863, 62.9168), cameraUpVector=(0.0904785, 0.894829, -0.437144), 
    cameraTarget=(0.568889, 0.0390902, 0.581579), viewOffsetX=2.92273, 
    viewOffsetY=1.69306)
session.viewports['Viewport: 1'].view.setValues(nearPlane=50.0253, 
    farPlane=78.9723, width=35.3321, height=16.5563, cameraPosition=(-15.8511, 
    13.6751, 60.8956), cameraUpVector=(0.11333, 0.849596, -0.515114), 
    cameraTarget=(0.584626, 0.00915954, 0.536499), viewOffsetX=2.83611, 
    viewOffsetY=1.64288)
session.viewports['Viewport: 1'].view.setValues(nearPlane=53.3112, 
    farPlane=75.6865, width=14.8839, height=6.97446, viewOffsetX=1.86065, 
    viewOffsetY=0.248914)
session.viewports['Viewport: 1'].view.setValues(nearPlane=53.4488, 
    farPlane=75.5489, width=14.9223, height=6.99246, viewOffsetX=1.82941, 
    viewOffsetY=-0.677155)
session.viewports['Viewport: 1'].view.setValues(nearPlane=53.8093, 
    farPlane=75.1883, width=12.5369, height=5.87468, viewOffsetX=1.50926, 
    viewOffsetY=-0.691018)
session.viewports['Viewport: 1'].view.setValues(nearPlane=53.828, 
    farPlane=75.1696, width=12.5412, height=5.87672, cameraPosition=(-15.8344, 
    13.7094, 60.8924), cameraUpVector=(0.130858, 0.849914, -0.510413), 
    cameraTarget=(0.601375, 0.0434588, 0.533294), viewOffsetX=1.50979, 
    viewOffsetY=-0.691258)
session.viewports['Viewport: 1'].view.setValues(nearPlane=49.9909, 
    farPlane=79.0068, width=34.679, height=16.2503, viewOffsetX=-2.4761, 
    viewOffsetY=-1.45836)
session.viewports['Viewport: 1'].view.setProjection(projection=PARALLEL)
session.viewports['Viewport: 1'].view.setValues(nearPlane=49.6865, 
    farPlane=78.4218, cameraPosition=(-9.56019, 12.3106, 62.1576), 
    cameraUpVector=(0.0581052, 0.846027, -0.529964), cameraTarget=(-2.45308, 
    -1.92029, -0.348925))
session.viewports['Viewport: 1'].view.setValues(nearPlane=54.7053, 
    farPlane=73.4028, width=12.1132, height=5.67614, cameraPosition=(-6.82719, 
    12.9833, 62.3152), cameraTarget=(0.279917, -1.24758, -0.191334))
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucency=ON)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.35)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.4)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.45)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.55)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.6)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.7)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.75)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.8)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.85)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.9)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.85)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.8)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.75)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.7)
session.viewports['Viewport: 1'].odbDisplay.commonOptions.setValues(
    translucencyFactor=0.7)
