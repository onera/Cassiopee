#=============================================================================
# Converter requires:
# ELSAPROD variable defined in environment
# C++ compiler
# Fortran compiler: defined in config.py
# Numpy
# KCore library
#=============================================================================
import os
from setuptools import setup
import KCore.Dist as Dist

prod = os.getenv("ELSAPROD")
if prod is None:
    raise ValueError("Environment variable ELSAPROD must be set.")

# Write setup.cfg file
Dist.writeSetupCfg()

# Write build info to file
Dist.writeBuildInfo("Converter/Converter.py")

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLibDir = Dist.checkModuleCassiopee("KCore")

# Test if libhdf5 exists
hdf, hdfIncDir, hdfLibDir, hdflibs = Dist.checkHdf()

# Test if libnetcdf exists
netcdf, netcdfIncDir, netcdfLibDir, netcdflibs = Dist.checkNetcdf()

# Test if libmpi exists
mpi, mpiIncDir, mpiLibDir, mpiLibs = Dist.checkMpi()
mpi4py, mpi4pyIncDir, mpi4pyLibDir = Dist.checkMpi4py()
if not mpi: mpi4py = False

prod = os.getenv("ELSAPROD")
if prod is None:
    raise ValueError("Environment variable ELSAPROD must be set.")

# Setting library paths
libraryDirs = ["build/" + prod, kcoreLibDir]
includeDirs = [numpyIncDir, kcoreIncDir]
libraries = ["converter", "kcore"]
ADDITIONALCPPFLAGS = []

if hdf:
    libraryDirs.append(hdfLibDir)
    includeDirs.append(hdfIncDir)
    for l in hdflibs: libraries.append(l)
if netcdf:
    libraryDirs.append(netcdfLibDir)
    includeDirs.append(netcdfIncDir)
    for l in netcdflibs: libraries.append(l)
if mpi:
    libraryDirs.append(mpiLibDir)
    includeDirs.append(mpiIncDir)
    libraries += mpiLibs
    ADDITIONALCPPFLAGS += ['-D_MPI']
if mpi4py:
    includeDirs.append(mpi4pyIncDir)
    ADDITIONALCPPFLAGS += ['-D_MPI4PY']

ok, libs, paths = Dist.checkFortranLibs()
libraryDirs += paths
libraries += libs
ok, libs, paths = Dist.checkCppLibs()
libraryDirs += paths
libraries += libs

# Extensions
extensionsList = Dist.createExtension(
    name="Converter.converter",
    includeDirs=includeDirs,
    libraryDirs=libraryDirs,
    libraries=libraries,
    extraCompileArgs=ADDITIONALCPPFLAGS
)

if Dist.getFromConfigDict("EXPRESSION"):
    extensionsList += Dist.createExtension(
        name="Converter.expression",
        sources=["Converter/Expression/Expression.cpp"],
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
