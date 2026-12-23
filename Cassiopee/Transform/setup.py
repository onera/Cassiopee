#=============================================================================
# Transform requires:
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
Dist.writeBuildInfo("Transform/Transform.py")

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLib = Dist.checkModuleCassiopee("KCore")

# Setting library paths
libraryDirs = ["build/" + prod, kcoreLib]
includeDirs = [numpyIncDir, kcoreIncDir]
libraries = ["transform", "kcore"]

ok, libs, paths = Dist.checkFortranLibs()
libraryDirs += paths
libraries += libs
ok, libs, paths = Dist.checkCppLibs()
libraryDirs += paths
libraries += libs

# Extensions
extensionsList = Dist.createExtension(
    name="Transform.transform",
    includeDirs=includeDirs,
    libraryDirs=libraryDirs,
    libraries=libraries
)

# Setup
setup(
    ext_modules=extensionsList,
    **Dist.getPyprojectLicenseOptions()
)
