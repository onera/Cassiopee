import KCore.Dist as Dist
additionalLibPaths = Dist.getAdditionalLibPaths()
additionalIncludePaths = Dist.getAdditionalIncludePaths()

MPEG = False
if MPEG:
    (mpeg, mpegIncDir, mpegLib) = Dist.checkMpeg()
else: mpeg = False

# choice of SHADERS version (120, 150 or 400) for GL (default = 400)
SHADERS1 = 400
# choice of SHADERS version (120, 150 or 400) for OSMESA (default = 150)
SHADERS2 = 150

mySystem = Dist.getSystem()
if mySystem[0] == 'Darwin':
    SHADERS1 = 120
    SHADERS2 = 120
    print('Info: Apple environment detected. Reverting to legacy shaders for OpenGL and OSMesa (120/120).')

def getShadersDir(version):
    if version == 400: return 'CPlot/Shaders'
    elif version == 150: return 'CPlot/Shaders150'
    elif version == 120: return 'CPlot/Shaders120'
    raise ValueError('Info: unknown SHADERS version: %s.' % version)

def getShaderSrcs(version):
    shadersDir = getShadersDir(version)
    shader_srcs = []
    if version == 400:
        shader_srcs += [
            shadersDir+'/'+'TesselationShaderManager.cpp',
            shadersDir+'/'+'TesselationControlShader.cpp',
            shadersDir+'/'+'TesselationEvaluationShader.cpp'
        ]
    shader_srcs += [
        shadersDir+'/'+'triggerShader.cpp',
        shadersDir+'/'+'FragmentShader.cpp',
        shadersDir+'/'+'VertexShader.cpp',
        shadersDir+'/'+'GeomShader.cpp',
        shadersDir+'/'+'ShaderObject.cpp',
        shadersDir+'/'+'Shader.cpp',
        shadersDir+'/'+'ShaderManager.cpp'
    ]
    return shader_srcs

#==============================================================================
# Fichiers C++
#==============================================================================
cpp_srcs = [
    'CPlot/render.cpp',
    'CPlot/delete.cpp',
    'CPlot/add.cpp',
    'CPlot/replace.cpp',
    'CPlot/createDL.cpp',
    'CPlot/configure.cpp',
    'CPlot/DataInstance.cpp',
    'CPlot/DataDL.cpp',
    'CPlot/fitView.cpp',
    'CPlot/panorama.cpp',
    'CPlot/blur.cpp',
    'CPlot/getStringsFromPyObj.cpp',
    'CPlot/pressKey.cpp',
    'CPlot/getAllVars.cpp',
    'CPlot/get.cpp',
    'CPlot/set.cpp',
    'CPlot/setFileName.cpp',
    'CPlot/getFileExt.cpp',
    'CPlot/Data.cpp',
    'CPlot/deactivatedZones.cpp',
    'CPlot/initZoneData.cpp',
    'CPlot/initZoneDataDL.cpp',
    'CPlot/createZones.cpp',
    'CPlot/codeFromRenderTag.cpp',
    'CPlot/StructZone.cpp',
    'CPlot/UnstructZone.cpp',
    'CPlot/Zone.cpp',
    'CPlot/ZoneImplDL.cpp',
    'CPlot/findMinMax.cpp',
    'CPlot/compSNorm.cpp',
    'CPlot/compUNorm.cpp',
    'CPlot/openGfx.cpp',
    'CPlot/keyboard.cpp',
    'CPlot/mouse.cpp',
    'CPlot/hide.cpp',
    'CPlot/Slot1D.cpp',
    'CPlot/Zone1D.cpp',
    'CPlot/display1D.cpp',
    'CPlot/Textures/noise.cpp',
    'CPlot/Textures/createTextures.cpp',
    'CPlot/Textures/createVoxelTexture.cpp',
    'CPlot/Textures/createColormapTexture.cpp',
    'CPlot/Display/display.cpp',
    'CPlot/Display/reshape.cpp',
    'CPlot/Display/displayBB.cpp',
    'CPlot/Display/fog.cpp',
    'CPlot/Display/setCursor.cpp',
    'CPlot/Display/light.cpp',
    'CPlot/Display/roll.cpp',
    'CPlot/Display/dist2BB.cpp',
    'CPlot/Display/computeSteps.cpp',
    'CPlot/Display/displayActivePoint.cpp',
    'CPlot/Display/displayFrameTex.cpp',
    'CPlot/Display/displayAnaglyph.cpp',
    'CPlot/Display/activateZone.cpp',
    'CPlot/Display/displaySEdges.cpp',
    'CPlot/Display/displayUEdges.cpp',
    'CPlot/Display/displaySMesh.cpp',
    'CPlot/Display/displaySMeshZone.cpp',
    'CPlot/Display/displayUMesh.cpp',
    'CPlot/Display/displayUMeshZone.cpp',
    'CPlot/Display/displayUMeshHOZone.cpp',
    'CPlot/Display/displaySSolid.cpp',
    'CPlot/Display/displaySSolidZone.cpp',
    'CPlot/Display/displayUSolid.cpp',
    'CPlot/Display/displayUSolidZone.cpp',
    'CPlot/Display/displayUSolidHOZone.cpp',
    'CPlot/Display/displayText.cpp',
    'CPlot/Display/displaySIsoSolid.cpp',
    'CPlot/Display/displaySIsoSolidZone.cpp',
    'CPlot/Display/displayUIsoSolid.cpp',
    'CPlot/Display/displayUIsoSolidZone.cpp',
    'CPlot/Display/createDLSMeshZone.cpp',
    'CPlot/Display/renderDLSMeshZone.cpp',
    'CPlot/Display/createDLUMeshZone.cpp',
    'CPlot/Display/createDLUMeshHOZone.cpp',
    'CPlot/Display/renderDLUMeshZone.cpp',
    'CPlot/Display/createDLSSolidZone.cpp',
    'CPlot/Display/renderDLSSolidZone.cpp',
    'CPlot/Display/createDLUSolidZone.cpp',
    'CPlot/Display/createDLUSolidHOZone.cpp',
    'CPlot/Display/renderDLUSolidZone.cpp',
    'CPlot/Display/renderDLUSolidHOZone.cpp',
    'CPlot/Display/createDLSIsoSolidZone.cpp',
    'CPlot/Display/renderDLSIsoSolidZone.cpp',
    'CPlot/Display/createDLUIsoSolidZone.cpp',
    'CPlot/Display/renderDLUIsoSolidZone.cpp',
    'CPlot/Display/displaySBBZone.cpp',
    'CPlot/Display/displayUBBZone.cpp',
    'CPlot/Display/displayPlot.cpp',
    'CPlot/Display/menu.cpp',
    'CPlot/Display/displayIsoLegend.cpp',
    'CPlot/Display/displayAxis.cpp',
    'CPlot/Display/displayNodes.cpp',
    'CPlot/Display/displayBillBoards.cpp',
    'CPlot/Display/displayAllBillBoards.cpp',
    'CPlot/Plugins/loadPlugins.cpp',
    'CPlot/Plugins/checkVariable.cpp',
    'CPlot/Plugins/findBlankedZones.cpp',
    'CPlot/Plugins/blanking.cpp',
    'CPlot/Plugins/colormaps.cpp',
    'CPlot/Plugins/select.cpp',
    'CPlot/Plugins/lookfor.cpp',
    'CPlot/Plugins/fopenw.cpp',
    'CPlot/Plugins/gl2ps.cpp',
    'CPlot/Plugins/writePPMFile.cpp',
    'CPlot/Plugins/imagePost.cpp',
    'CPlot/Plugins/mouseClick.cpp',
    'CPlot/Fonts/OpenGLText.cpp',
    'CPlot/GLUT/freeglut_callbacks.c',
    'CPlot/GLUT/freeglut_cursor.c',
    'CPlot/GLUT/freeglut_display.c',
    'CPlot/GLUT/freeglut_ext.c',
    'CPlot/GLUT/freeglut_font.c',
    'CPlot/GLUT/freeglut_font_data.c',
    'CPlot/GLUT/freeglut_gamemode.c',
    'CPlot/GLUT/freeglut_geometry.c',
    'CPlot/GLUT/freeglut_glutfont_definitions.c',
    'CPlot/GLUT/freeglut_init.c',
    'CPlot/GLUT/freeglut_input_devices.c',
    'CPlot/GLUT/freeglut_joystick.c',
    'CPlot/GLUT/freeglut_main.c',
    'CPlot/GLUT/freeglut_menu.c',
    'CPlot/GLUT/freeglut_misc.c',
    'CPlot/GLUT/freeglut_overlay.c',
    'CPlot/GLUT/freeglut_spaceball.c',
    'CPlot/GLUT/freeglut_state.c',
    'CPlot/GLUT/freeglut_stroke_mono_roman.c',
    'CPlot/GLUT/freeglut_stroke_roman.c',
    'CPlot/GLUT/freeglut_structure.c',
    'CPlot/GLUT/freeglut_teapot.c',
    'CPlot/GLUT/freeglut_videoresize.c',
    'CPlot/GLUT/freeglut_window.c',
    'CPlot/GLUT/freeglut_xinput.c'
]

# png
cpp_srcs += [
    "CPlot/Plugins/writePNGFile.cpp",
    "CPlot/Textures/createPngTexture.cpp"
]
# jpg
cpp_srcs += ["CPlot/Textures/createJpgTexture.cpp"]

if mpeg:
    cpp_srcs += ["CPlot/Plugins/writeMPEGFrame.cpp"]
else:
    cpp_srcs += ["CPlot/Plugins/writeMPEGFrame_stub.cpp"]

# OpenGL specific lib
cpp_srcs1 = [
    'CPlot/displayNew.cpp',
    'CPlot/displayAgain.cpp',
    'CPlot/finalizeExport.cpp',
    'CPlot/Display/frustum.cpp',
    'CPlot/Plugins/screenDump.cpp',
    'CPlot/GLEW/glew.c'
]

# OSMesa specific lib
cpp_srcs2 = [
    'CPlot/displayNew2.cpp',
    'CPlot/displayAgain2.cpp',
    'CPlot/finalizeExport2.cpp',
    'CPlot/Display/frustum2.cpp',
    'CPlot/Plugins/screenDump2.cpp',
    'CPlot/GLEW/glew2.c'
]

# Shader sources:
# if GL and OSMESA use the same SHADERS version,
# compile the sources once in the same lib (cpp_srcs -> cplot)
# otherwise, use two separated libs (cpp_srcs1 -> cplot1 and cpp_srcs2 -> cplot2)
if SHADERS1 == SHADERS2:
    cpp_srcs += getShaderSrcs(SHADERS1)
else:
    cpp_srcs1 += getShaderSrcs(SHADERS1)
    cpp_srcs2 += getShaderSrcs(SHADERS2)
