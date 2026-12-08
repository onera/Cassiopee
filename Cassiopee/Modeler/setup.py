#=============================================================================
# Modeler requires:
# ELSAPROD variable defined in environment
# C++ compiler
# Numpy
# KCore, Converter, Generator, Transform
#=============================================================================
import os
from setuptools import setup
import KCore.Dist as Dist

# Write setup.cfg file
Dist.writeSetupCfg()

# Write build info to file
Dist.writeBuildInfo("Modeler/Modeler.py")

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLibDir = Dist.checkModuleCassiopee("KCore")

prod = os.getenv("ELSAPROD")
if prod is None:
    raise ValueError("Environment variable ELSAPROD must be set.")

# Setting library paths
libraryDirs = ["build/" + prod, kcoreLibDir]
includeDirs = [numpyIncDir, kcoreIncDir]
libraries = ["kcore", "modeler", "modeler"]
(ok, libs, paths) = Dist.checkCppLibs()
libraryDirs += paths
libraries += libs

# Extensions
extensionsList = Dist.createExtension(
    name="Modeler.modeler",
    includeDirs=includeDirs,
    libraryDirs=libraryDirs,
    libraries=libraries
)

# Setup
setup(
    ext_modules=extensionsList,
    **Dist.getPyprojectLicenseOptions()
)
