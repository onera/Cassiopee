#=============================================================================
# CPlot requires:
# C++ compiler
# Numpy
# KCore
# GL
# optional: MPEG, OSMesa
#=============================================================================
import os
import shutil
from setuptools import setup
from setuptools.command.build_py import build_py
import KCore.Dist as Dist

class build_py_copy_scons(build_py):
    folders = ("themes", "Shaders")
    def run(self):
        super().run()
        for folder in self.folders:
            src = os.path.join(Dist.getInstallPath(), "CPlot", folder)
            dst = os.path.join(self.build_lib, "CPlot", folder)
            shutil.copytree(src, dst, dirs_exist_ok=True)

    def get_outputs(self, include_bytecode=1):
        outputs = super().get_outputs(include_bytecode)
        dst = os.path.join(self.build_lib, "CPlot")
        for folder in self.folders:
            for root, _, files in os.walk(os.path.join(dst, folder)):
                outputs.extend(os.path.join(root, f) for f in files)
        return list(dict.fromkeys(outputs))

prod = os.getenv("ELSAPROD")
if prod is None:
    raise ValueError("Environment variable ELSAPROD must be set.")

# Write setup.cfg file
Dist.writeSetupCfg()

# Write build info to file
Dist.writeBuildInfo("CPlot/CPlot.py")

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLibDir = Dist.checkModuleCassiopee("KCore")

# Test if libmpi exists
mpi, mpiIncDir, mpiLibDir, mpiLibs = Dist.checkMpi()

# Test if GL exists
#(isGL, GLIncDir, GLLibDir) = Dist.checkGL()
isGL = True; GLIncDir = []; GLLibDir = []

# Test if OSMesa exists
OSMesa, OSMesaIncDir, OSMesaLibDir, OSMesaLibname = Dist.checkOSMesa()

# Setting library paths
libraryDirs = ["build/" + prod]
includeDirs = [numpyIncDir, kcoreIncDir, kcoreLibDir + '/../include']
libraries = []
ADDITIONALCPPFLAGS = []

ok, libs, paths = Dist.checkCppLibs()
libraryDirs += paths
libraries += libs
ok, libs, paths = Dist.checkFortranLibs()
libraryDirs += paths
libraries += libs

# Test if MPEG exists
if Dist.getFromConfigDict("MPEG"):
    mpeg, mpegIncDir, mpegLib = Dist.checkMpeg()
    if mpeg:
        libraries += ["avcodec", "avutil"]
        libraryDirs += [mpegLib]
        includeDirs += [mpegIncDir]

libraryDirs += [kcoreLibDir]
libraries += ["kcore"]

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

# Extensions
ADDITIONALCPPFLAGS += ['-D__SHADERS__']
if mpi:
    libraryDirs.append(mpiLibDir)
    includeDirs.append(mpiIncDir)
    libraries += mpiLibs
    ADDITIONALCPPFLAGS += ['-D_MPI']

extensionsList = []
if isGL:
    shadersDir1 = Dist.getShadersDir("OpenGL")
    extensionsList += Dist.createExtension(
        name="CPlot.cplot",
        includeDirs=[shadersDir1] + includeDirs,
        libraryDirs=libraryDirs,
        libraries=["cplot", "cplot1", "cplot", "cplot1"] + libGL + libraries,
        extraCompileArgs=ADDITIONALCPPFLAGS
    )

if OSMesa:
    shadersDir2 = Dist.getShadersDir("OSMesa")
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
    cmdclass={"build_py": build_py_copy_scons},
    **Dist.getPyprojectLicenseOptions()
)
