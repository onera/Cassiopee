#=============================================================================
# Geom requires:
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
Dist.writeBuildInfo("Geom/Geom.py")

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLibDir = Dist.checkModuleCassiopee("KCore")

# Setting library paths
ADDITIONALCPPFLAGS = []
includeDirs = [numpyIncDir, kcoreIncDir]
libraryDirs = ["build/" + prod, kcoreLibDir]
libraries = ["geom", "kcore"]

ok, libs, paths = Dist.checkFortranLibs()
libraryDirs += paths
libraries += libs
ok, libs, paths = Dist.checkCppLibs()
libraryDirs += paths
libraries += libs

if Dist.getFromConfigDict("ADOLC"):
    adolc, adolcIncDir, adolcLibDir, adolcLib = Dist.checkAdolc()
    if adolc:
        includeDirs += [adolcIncDir]
        ADDITIONALCPPFLAGS = ["-DE_ADOLC"]
        libraryDirs += [adolcLibDir]
        libraries.append("dgeom")
        libraries.append(adolcLib)

# Extensions
extensionsList = Dist.createExtension(
    name="Geom.geom",
    includeDirs=includeDirs,
    libraryDirs=libraryDirs,
    libraries=libraries,
    extraCompileArgs=ADDITIONALCPPFLAGS,
    extraLinkArgs=ADDITIONALCPPFLAGS
)

# Setup
setup(
    ext_modules=extensionsList,
    **Dist.getPyprojectLicenseOptions()
)
