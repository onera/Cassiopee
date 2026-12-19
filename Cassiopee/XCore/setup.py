#=============================================================================
# XCore requires:
# ELSAPROD variable defined in environment
# C++ compiler
# Numpy, MPI
# KCore library
#=============================================================================
import os
from setuptools import setup
import KCore.Dist as Dist

# Write setup.cfg file
Dist.writeSetupCfg()

# Write build info to file
Dist.writeBuildInfo("XCore/XCore.py")

# Get compilers from Distutils
cc, cxx, opt, basecflags, ccshared, ldshared, so_ext = Dist.getDistUtilsCompilers()

# Python
pythonVersion, pythonIncDir, pythonLibDir, pythonLibs = Dist.checkPython()

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLibDir = Dist.checkModuleCassiopee("KCore")

# Test if fortran exists
ok, fortranLibs, fortranLibDir = Dist.checkFortranLibs()

# Test if libmpi exists
mpi, mpiIncDir, mpiLibDir, mpiLibs = Dist.checkMpi()
mpi4py, mpi4pyIncDir, mpi4pyLibDir = Dist.checkMpi4py()

prod = os.getenv("ELSAPROD")
if prod is None:
    raise ValueError("Environment variable ELSAPROD must be set.")

# Setting library paths
libraryDirs = ["build/" + prod, kcoreLibDir] + fortranLibDir
includeDirs = [numpyIncDir, kcoreIncDir]
libraries = ["xcore"]

PARADIGMA = Dist.getFromConfigDict("PARADIGMA", 0)
if Dist.getFromConfigDict("ZOLTAN", False) and mpi: libraries += ["zoltan"]
if Dist.getFromConfigDict("SCOTCH", False): libraries += ["scotch1", "scotch2"]
if PARADIGMA != 0: libraries += ["pdm"]
libraries += ["kcore"]
libraries += fortranLibs

mySystem = Dist.getSystem()
if mySystem[0] == 'mingw':
    libraries += ["wsock32"]

if cc == 'icc':
    ADDITIONALCPPFLAGS = ['-fpermissive']
elif cc == 'gcc':
    ADDITIONALCPPFLAGS = ['-fpermissive']
else:
    ADDITIONALCPPFLAGS = []

if mpi:
    libraryDirs.append(mpiLibDir)
    includeDirs.append(mpiIncDir)
    ADDITIONALCPPFLAGS += ['-D_MPI']
    libraries += ["ptscotch", "scotch1", "scotch2", "scotch1"]
if mpi4py:
    includeDirs.append(mpi4pyIncDir)
if mpi: libraries += mpiLibs

ok, libs, paths = Dist.checkCppLibs()
libraryDirs += paths
libraries += libs

# Extensions
extensionsList = Dist.createExtension(
    name="XCore.xcore",
    includeDirs=includeDirs,
    libraryDirs=libraryDirs,
    libraries=libraries,
    extraCompileArgs=ADDITIONALCPPFLAGS
)

cython = Dist.checkCython()
extensionsListPyx = []
paradigmaDir = ""
def cythonize(srcs, include_path): return []

if cython and mpi and mpi4py:
    if PARADIGMA != 0:
        from Cython.Build import cythonize
        if PARADIGMA == 1: paradigmaDir = "XCore/paradigma"
        else: paradigmaDir = "XCore/paradigma23"
        includeDirs = [
            paradigmaDir,
            f"{paradigmaDir}/ppart",
            f"{paradigmaDir}/struct",
            f"{paradigmaDir}/pario",
            f"{paradigmaDir}/mesh",
            f"{paradigmaDir}/meshgen",
            f"{paradigmaDir}/mpi_wrapper",
            f"{paradigmaDir}/util"
        ] + includeDirs + [pythonIncDir]
        srcfile = os.path.join(os.getenv("CASSIOPEE"), "Cassiopee", "XCore", "srcs.json")
        srcs = Dist.readSourceFiles(srcfile)
        pyx_srcs =  Dist.getSourceFiles(srcs, language="pyx")
        for c in pyx_srcs:
            name = c.replace('.pyx', '')
            names = name.split('/')
            name = names[0] + '.' + names[-1]
            extensionsListPyx += Dist.createExtension(
                name=name,
                sources=[c],
                includeDirs=includeDirs,
                libraryDirs=libraryDirs,
                libraries=libraries,
                extraCompileArgs=ADDITIONALCPPFLAGS,
                language="c++"
            )

# Setup
setup(
    ext_modules=extensionsList + cythonize(
        extensionsListPyx,
        include_path=[paradigmaDir]
    ),
    **Dist.getPyprojectLicenseOptions()
)
