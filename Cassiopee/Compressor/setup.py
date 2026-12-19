#=============================================================================
# Compressor requires:
# C++ compiler
# Numpy
# KCore
#=============================================================================
import os
from setuptools import setup
import KCore.Dist as Dist

# Write setup.cfg file
Dist.writeSetupCfg()

# Write build info to file
Dist.writeBuildInfo("Compressor/Compressor.py")

# Test if numpy exists
numpyVersion, numpyIncDir, numpyLibDir = Dist.checkNumpy()

# Test if kcore exists
kcoreVersion, kcoreIncDir, kcoreLibDir = Dist.checkModuleCassiopee("KCore")

prod = os.getenv("ELSAPROD")
if prod is None:
    raise ValueError("Environment variable ELSAPROD must be set.")

# Setting library paths
libraryDirs = ['build/' + prod, kcoreLibDir]
includeDirs = [numpyIncDir, kcoreIncDir]
libraries = ["compressor", "kcore"]
ok, libs, paths = Dist.checkCppLibs()
libraryDirs += paths
libraries += libs

# Extensions
extensionsList = Dist.createExtension(
    name="Compressor.compressor",
    includeDirs=includeDirs,
    libraryDirs=libraryDirs,
    libraries=libraries + ["kzstd"]
)

additionalLibs = []
if Dist.getFromConfigDict("SZ", False):
    mySystem = Dist.getSystem()
    if mySystem[0] == 'mingw':
        additionalLibs += ["z"] # sometimes zlib1
    else:
        additionalLibs += ["z"]
    extensionsList += Dist.createExtension(
        name="Compressor.sz.csz",
        sources=["Compressor/sz/compressor.cpp"],
        includeDirs=includeDirs + ["Compressor/sz/include"],
        libraryDirs=libraryDirs,
        libraries=["ksz", "kzstd"] + libraries + additionalLibs
    )
if Dist.getFromConfigDict("ZFP", False):
    extensionsList += Dist.createExtension(
        name="Compressor.zfp.czfp",
        sources=["Compressor/zfp/compressor.cpp"],
        includeDirs=includeDirs + ["Compressor/zfp/include"],
        libraryDirs=libraryDirs,
        libraries=["kzfp"] + libraries + additionalLibs
    )

# Setup
setup(
    ext_modules=extensionsList,
    **Dist.getPyprojectLicenseOptions()
)
