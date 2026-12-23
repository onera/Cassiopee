#=============================================================================
# Distributor2 requires:
# C++ compiler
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
Dist.writeBuildInfo("Distributor2/Distributor2.py")

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLibDir = Dist.checkModuleCassiopee("KCore")

# Setting library paths
libraryDirs = ['build/' + prod, kcoreLibDir]
includeDirs = [numpyIncDir, kcoreIncDir]
libraries = ["distributor2", "kcore"]

ok, libs, paths = Dist.checkCppLibs()
libraryDirs += paths
libraries += libs
ok, libs, paths = Dist.checkFortranLibs()
libraryDirs += paths
libraries += libs

# Extensions
extensionsList = Dist.createExtension(
    name="Distributor2.distributor2",
    includeDirs=includeDirs,
    libraryDirs=libraryDirs,
    libraries=libraries
)

# Setup
setup(
    ext_modules=extensionsList,
    **Dist.getPyprojectLicenseOptions()
)
