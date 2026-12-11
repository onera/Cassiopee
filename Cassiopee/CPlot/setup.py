#=============================================================================
# CPlot requires:
# C++ compiler
# Numpy
# KCore
# GL
# optional: MPEG, OSMesa
#=============================================================================
import os
from setuptools import setup
from importlib.util import spec_from_file_location, module_from_spec
import KCore.Dist as Dist

def loadModuleFromPath(modname):
    # Load a Python file by filesystem path (PEP-517 isolated build requirement)
    helper = os.path.join(os.path.dirname(__file__), modname + ".py")
    spec = spec_from_file_location(modname, helper)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

# Write setup.cfg file
Dist.writeSetupCfg()

# Write build info to file
Dist.writeBuildInfo("CPlot/CPlot.py")

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLibDir = Dist.checkModuleCassiopee("KCore")

prod = os.getenv("ELSAPROD")
if prod is None:
    raise ValueError("Environment variable ELSAPROD must be set.")

# Setting library paths
libraryDirs = ["build/" + prod]
includeDirs = [numpyIncDir, kcoreIncDir, kcoreLibDir + '/../include']

libraries = []
ok, libs, paths = Dist.checkCppLibs()
libraryDirs += paths
libraries += libs
ok, libs, paths = Dist.checkFortranLibs()
libraryDirs += paths
libraries += libs

# Test if MPEG exists
srcs = loadModuleFromPath('srcs')
if srcs.MPEG:
    mpeg, mpegIncDir, mpegLib = Dist.checkMpeg()
    if mpeg:
        libraries += ["avcodec", "avutil"]
        libraryDirs += [mpegLib]
        includeDirs += [mpegIncDir]

libraryDirs += [kcoreLibDir]
libraries += ["kcore"]

# Test if libmpi exists
mpi, mpiIncDir, mpiLibDir, mpiLibs = Dist.checkMpi()

# Test if GL exists
#(isGL, GLIncDir, GLLibDir) = Dist.checkGL()
isGL = True; GLIncDir = []; GLLibDir = []

mySystem = Dist.getSystem()
if mySystem[0] == 'mingw' and mySystem[1] == '32':
    libraries += ["wsock32", "winmm", "gdi32"]
    libGL = ['opengl32', 'glu32']
elif mySystem[0] == 'mingw' and mySystem[1] == '64':
    libraries += ["wsock32", "winmm", "gdi32"]
    libGL = ['opengl32', 'glu32']
elif mySystem[0] == 'Darwin':
    libraries += ["X11", "Xmu"]
    libGL = ['GL', 'GLU']
else:
    libraries += ["Xi", "Xmu", "rt"]
    libGL = ['GL', 'GLU']

# Test if OSMesa exists
OSMesa, OSMesaIncDir, OSMesaLibDir, OSMesaLibname = Dist.checkOSMesa()

# Extensions
ADDITIONALCPPFLAGS = ['-D__SHADERS__']
if mpi:
    libraryDirs.append(mpiLibDir)
    includeDirs.append(mpiIncDir)
    libraries += mpiLibs
    ADDITIONALCPPFLAGS += ['-D_MPI']

extensionsList = []
if isGL:
    shadersDir1 = srcs.getShadersDir(srcs.SHADERS1)
    extensionsList += Dist.createExtension(
        name="CPlot.cplot",
        includeDirs=[shadersDir1] + includeDirs,
        libraryDirs=libraryDirs,
        libraries=["cplot", "cplot1", "cplot", "cplot1"] + libGL + libraries,
        extraCompileArgs=ADDITIONALCPPFLAGS
    )

if OSMesa:
    shadersDir2 = srcs.getShadersDir(srcs.SHADERS2)
    extensionsList += Dist.createExtension(
        name="CPlot.cplotOSMesa",
        includeDirs=[shadersDir2] + includeDirs + [OSMesaIncDir],
        libraryDirs=libraryDirs + [OSMesaLibDir],
        libraries=["cplot", "cplot2", "cplot", "cplot2", OSMesaLibname] + libGL + libraries,
        extraCompileArgs=ADDITIONALCPPFLAGS + ["-D__MESA__"]
    )

# Setup
setup(
    ext_modules=extensionsList,
    **Dist.getPyprojectLicenseOptions()
)
