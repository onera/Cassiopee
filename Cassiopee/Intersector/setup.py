#=============================================================================
# Intersector requires:
# ELSAPROD variable defined in environment
# C++ compiler
# Fortran compiler: defined in config.py
# Numpy
# KCore library
#=============================================================================
import os
from setuptools import setup
import KCore.Dist as Dist

# Write setup.cfg file
Dist.writeSetupCfg()

# Write build info to file
Dist.writeBuildInfo("Intersector/Intersector.py")

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLibDir = Dist.checkModuleCassiopee("KCore")

# Test if xcore exists
#(xcoreVersion, xcoreIncDir, xcoreLibDir) = Dist.checkModuleCassiopee("XCore")

# Test if libmpi exists
(mpi, mpiIncDir, mpiLibDir, mpiLibs) = Dist.checkMpi()
(mpi4py, mpi4pyIncDir, mpi4pyLibDir) = Dist.checkMpi4py()

prod = os.getenv("ELSAPROD")
if prod is None:
    raise ValueError("Environment variable ELSAPROD must be set.")

# Setting library paths
libraryDirs = ["build/" + prod, kcoreLibDir]
includeDirs = [numpyIncDir, kcoreIncDir]
libraries = ["intersector", "kcore"]
ADDITIONALCPPFLAGS = []
if mpi:
    libraryDirs.append(mpiLibDir)
    includeDirs.append(mpiIncDir)
    ADDITIONALCPPFLAGS += ['-D_MPI']
if mpi4py:
    includeDirs.append(mpi4pyIncDir)

if mpi: libraries += mpiLibs

ok, libs, paths = Dist.checkFortranLibs()
libraryDirs += paths; libraries += libs
ok, libs, paths = Dist.checkCppLibs()
libraryDirs += paths; libraries += libs

# Extensions
extensionsList = Dist.createExtension(
    name="Intersector.intersector",
    includeDirs=includeDirs,
    libraryDirs=libraryDirs,
    libraries=libraries,
    extraCompileArgs=ADDITIONALCPPFLAGS
)

# Setup
setup(
    ext_modules=extensionsList,
    **Dist.getPyprojectLicenseOptions()
)
