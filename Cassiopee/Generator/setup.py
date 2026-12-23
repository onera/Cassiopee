#=============================================================================
# Generator requires:
# ELSAPROD variable defined in environment
# C++ compiler
# Fortran compiler
# Numpy
# KCore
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
Dist.writeBuildInfo("Generator/Generator.py")

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLibDir = Dist.checkModuleCassiopee("KCore")

# Setting library paths
libraryDirs = ["build/" + prod, kcoreLibDir]
includeDirs = [numpyIncDir, kcoreIncDir]
libraries = ["generator", "generator2", "generator3", "kcore"]

ok, libs, paths = Dist.checkFortranLibs()
libraryDirs += paths
libraries += libs
ok, libs, paths = Dist.checkCppLibs()
libraryDirs += paths
libraries += libs

# Extensions
extensionsList = Dist.createExtension(
    name="Generator.generator",
    includeDirs=includeDirs,
    libraryDirs=libraryDirs,
    libraries=libraries
)

# Setup
setup(
    ext_modules=extensionsList,
    **Dist.getPyprojectLicenseOptions()
)
