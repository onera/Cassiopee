# Functions used in *Cassiopee* modules setup.py
import os
import sys
import platform
import glob
import subprocess
import shutil
import json
from copy import deepcopy

# System configuration dictionary
CONFIGDICT = {}

#==============================================================================
# Getter functions for DEBUG and EDOUBLEINT/GDOUBLEINT
#==============================================================================
def DEBUG():
    """Toggle to True for compiling for debug (valgrind, inspector, sanitizer)"""
    elsaprod = os.getenv("ELSAPROD", "")
    return "_DBG" in elsaprod or getFromConfigDict("DEBUG", False)

def EDOUBLEINT():
    """Toggle to True for compiling all integers in i8"""
    elsaprod = os.getenv("ELSAPROD", "")
    return "_i8" in elsaprod or getFromConfigDict("EDOUBLEINT", False)

def GDOUBLEINT():
    """Toggle to True for compiling global index in i8"""
    elsaprod = os.getenv("ELSAPROD", "")
    return "_i8" in elsaprod or getFromConfigDict("GDOUBLEINT", False)

#==============================================================================
# System configuration using installBase.json / installBaseUser.json
#==============================================================================
def setConfigDict(installDict=None):
    global CONFIGDICT
    # Template
    installDictTemplate = {
        "description": "Default",
        # compilers
        "f77compiler": "gfortran",
        "f90compiler": "gfortran",
        "Cppcompiler": "gcc",
        # compiler options
        "CppAdditionalOptions": [],
        "f77AdditionalOptions": [],
        "NvccAdditionalOptions": [],
        # paths
        "additionalIncludePaths": [],
        "additionalLibPaths": [],
        # libraries
        "additionalLibs": [],
        "NUGA": True,              # KCore
        "EXPRESSION": True,        # Converter
        # build
        "DEBUG": False,
        "EDOUBLEINT": False,
        "GDOUBLEINT": False,
        "useOMP": True,
        "static": False,
        "useCuda": False,
        # third parties - bundled
        "METIS": True,             # KCore
        "PNG": True,               # KCore
        "JPEG": True,              # KCore
        "SCOTCH": True,            # XCore
        "ZOLTAN": False,           # XCore
        "PARADIGMA": 0,            # XCore
        "NETGEN": True,            # Generator
        "TETGEN": True,            # Generator
        "MMGS": True,              # Generator
        "USURP": False,            # Post
        "STREAMLINE2": True,       # Post
        "ZSTD": True,              # Compressor
        "SZ": True,                # Compressor
        "ZFP": True,               # Compressor
        "MPEG": False,             # CPlot
        "SHADERS_OPENGL_VER": 400, # CPlot
        "SHADERS_OSMESA_VER": 150, # CPlot
        "GORDON": True,            # OCC
        # third parties - external
    }

    if installDict is None:
        # Read installBase
        distDir = os.path.dirname(__file__)
        filename = os.path.join(distDir, "installBase.json")
        try:
            with open(filename, "r", encoding="utf-8") as f:
                installDict = json.load(f)
        except OSError as e:
            raise OSError(f"Cannot read file {filename}.") from e
        installDictUser = {}
        filename = os.path.join(distDir, "installBaseUser.json")
        try:
            with open(filename, "r", encoding="utf-8") as f:
                installDictUser = json.load(f)
        except OSError:
            pass
        installDict = {**installDict, **installDictUser}

    # Check if the prod is listed in installDict
    cassProd = None
    prod = os.getenv("ELSAPROD", None)
    if prod is not None:
        prod = prod.replace('_i8', '').replace('_DBG', '')
        # check if machine contains a branch name and if so, remove it from the prod
        # this cannot be detected using the ELSAPROD alone as the prefix '_b-' is
        # replaced with '_' in Envs/sh_Cassiopee_local
        mac = os.getenv("MACHINE", None)
        if mac is not None:
            mac = mac.replace('_i8', '').replace('_DBG', '').split('_b-')
            if len(mac) == 2:
                branchName = mac[1]
                prod = prod.replace('_' + branchName, '')
            if mac[0] in installDict: cassProd = mac[0]
            else:
                if prod in installDict: cassProd = prod
        else:
            if prod in installDict: cassProd = prod

    if cassProd is None:  # prod not found in installDict, use default
        print(f"Warning: {prod} not found in KCore/installBase.json nor "
              "in $CASSIOPEE/etc/installBaseUser.json.\n"
              "Warning: using default compilers and options.\n"
              "Warning: to change that, add a config in "
              "$CASSIOPEE/etc/installBaseUser.json.")
        cassProd = 'default'

    # Combine template and installDict
    CONFIGDICT = {**installDictTemplate, **installDict[cassProd]}

    # Expand environment variables in paths and compiler options
    for key in (
        "CppAdditionalOptions",
        "f77AdditionalOptions",
        "additionalIncludePaths",
        "additionalLibPaths",
    ):
        CONFIGDICT[key] = [os.path.expandvars(path) for path in CONFIGDICT[key]]

def getConfigDict():
    global CONFIGDICT
    if not CONFIGDICT: setConfigDict()
    return CONFIGDICT

def getFromConfigDict(key=None, default=None):
    global CONFIGDICT
    if not CONFIGDICT: setConfigDict()
    return CONFIGDICT.get(key, default)

#==============================================================================
# Check module import
# Write SUCCESS or FAILED (with colored output)
#==============================================================================
def checkModuleImport(moduleName):
    # Remove . from PYTHONPATH
    try: del sys.path[sys.path.index('')]
    except: pass
    try: del sys.path[sys.path.index(os.getcwd())]
    except: pass
    # Try to detect if colored output is supported
    color = False
    if sys.stdout.isatty(): color = True

    # sec / lock
    #moduleBase = moduleName.split('.')[0]
    #os.chmod(moduleBase, 0o700)

    # try import module
    try:
        __import__(moduleName)
        if color:
            print("\033[32m%s correctly installed.\033[0m"%moduleName)
        else: print("%s correctly installed."%moduleName)
    except Exception as inst:
        if color:
            print("\033[31mFAILED: %s\033[0m"%inst)
            print("\033[31mFAILED: %s badly installed.\033[0m"%moduleName)
        else:
            print("FAILED: %s"%inst)
            print("FAILED: %s badly installed."%moduleName)

#==============================================================================
# Return informations on the current operating system
# Return: Unix, Windows, Darwin, Java, mingw + bits of the system ('32', '64')
#==============================================================================
def getSystem():
    # Detection Mingw
    try:
        # On se base en premier sur ELSAPROD
        key = os.environ['ELSAPROD']
        if key == 'win64': return ['mingw', '64']
        elif key == 'win32': return ['mingw', '32']
        elif key == 'msys64': return ['mingw', '64']
        elif key == 'msys64p3': return ['mingw', '64']
        elif key == 'msys32': return ['mingw', '32']
        key = os.environ['MSYSTEM']
        if key == 'MINGW32': return ['mingw', '32']
        elif key == 'MINGW64': return ['mingw', '64']
    except: pass
    # System bits
    bits = '32'
    try:
        bits = platform.architecture()[0]
        bits = bits[0:2]
    except: pass
    # Windows, unix, mac
    name = platform.uname()
    return [name[0], bits]

#==============================================================================
# Get name of the Data folder
#==============================================================================
def getDataFolderName(name='Data'):
    elsaprod = os.getenv("ELSAPROD")
    if elsaprod is not None: name += '_' + elsaprod
    else: name += '_Cassiopee'
    if sys.version_info[0] == 2: name += '2'
    return name

#==============================================================================
# Check all (python, numpy, C++, fortran, hdf, mpi, mpi4py, png, osmesa, mpeg)
#==============================================================================
def checkAll(summary=True):
    additionalLibPaths = getAdditionalLibPaths()
    additionalIncludePaths = getAdditionalIncludePaths()
    useCuda = getFromConfigDict("useCuda", False)

    out = []
    try:
        (pythonVersion, pythonIncDir, pythonLibDir, pythonLibs) = checkPython()
        out += ['Python: %s'%pythonVersion]
    except: out += ['Python: include is missing.']
    try:
        numpyVersion, numpyIncDir, numpyLibDir = checkNumpy()
        out += ['Numpy: %s'%numpyVersion]
    except: out += ['Numpy: is missing or numpy includes are missing.']
    (ok, CppLibs, CppLibPaths) = checkCppLibs()
    if ok: out += ['C++: OK (%s, %s).'%(CppLibs, CppLibPaths)]
    else: out += ['C++: Fail.']
    (ok, FLibs, FLibPaths) = checkFortranLibs()
    if ok: out += ['f77: OK (%s, %s).'%(FLibs, FLibPaths)]
    else: out += ['f77: Fail.']
    (ok, hdfIncDir, hdfLibDir, hdflibs) = checkHdf()
    if ok: out += ['hdf: OK (%s, %s).'%(hdfIncDir, hdfLibDir)]
    else: out += ['hdf: missing (%s, %s).'%(hdfIncDir, hdfLibDir)]
    (ok, pngIncDir, pngLibDir) = checkPng()
    if ok: out += ['png: OK (%s, %s).'%(pngIncDir, pngLibDir)]
    else: out += ['png: missing (%s, %s).'%(pngIncDir, pngLibDir)]
    (ok, osmesaIncDir, osmesaLibDir, libname) = checkOSMesa(additionalLibPaths, additionalIncludePaths)
    if ok: out += ['osmesa: OK (%s, %s).'%(osmesaIncDir, osmesaLibDir)]
    else: out += ['osmesa: missing (%s, %s).'%(osmesaIncDir, osmesaLibDir)]
    (ok, mpegIncDir, mpegLibDir) = checkMpeg()
    if ok: out += ['mpeg: OK (%s, %s).'%(mpegIncDir, mpegLibDir)]
    else: out += ['mpeg: missing (%s, %s).'%(mpegIncDir, mpegLibDir)]
    (ok, mpiIncDir, mpiLibDir, mpiLibs) = checkMpi()
    if ok: out += ['mpi: OK (%s, %s).'%(mpiIncDir, mpiLibDir)]
    else: out += ['mpi: missing (%s %s).'%(mpiIncDir, mpiLibDir)]
    (ok, mpi4pyIncDir, mpi4pyLibDir) = checkMpi4py()
    if ok: out += ['mpi4py: OK (%s).'%(mpi4pyIncDir)]
    else: out += ['mpi4py: missing (%s).'%(mpi4pyIncDir)]

    if useCuda:
        (ok, cudaIncDir, cudaLib, cudaBin) = checkCuda()
        if ok: out += ['cuda: used (%s)'%(cudaIncDir)]
        else: out += ['cuda: missing. Not used (%s).'%(cudaIncDir)]
    if summary:
        print('Summary:')
        print('========')
        for i in out: print(i)

#==============================================================================
# Check python includes / libs
#==============================================================================
def checkPython():
    from setuptools._distutils import sysconfig
    pythonVersion = sysconfig.get_python_version()

    pythonIncDir = sysconfig.get_python_inc()
    if not os.path.exists(pythonIncDir):
        raise OSError("Error: Python includes are required for the compilation of Cassiopee modules.")

    pythonLibDir = sysconfig.get_python_lib()
    try:
        a = sysconfig.get_config_var('LDLIBRARY')
        a = a.replace('lib', '')
        a = a.replace('.a', '')
        a = a.replace('.so', '')
        pythonLibs = [a]
    except: pythonLibs = []
    return (pythonVersion, pythonIncDir, pythonLibDir, pythonLibs)

#=============================================================================
# Check numpy include / module
#=============================================================================
def checkNumpy():
    numpyVersion = False
    numpyIncDir = ''
    try:
        import numpy
        numpyIncDir = numpy.get_include()
        numpyVersion = numpy.__version__
    except ImportError:
        raise ImportError("Error: numpy is required for the compilation of Cassiopee modules.")

    if not os.path.exists(numpyIncDir):
        raise ImportError("Error: numpy includes are required for the compilation of Cassiopee modules.")

    return (numpyVersion, numpyIncDir, '')

#=============================================================================
# Retourne le chemin d'installation des modules
#=============================================================================
def getInstallPath(moduleFilePath=None):
    from pathlib import Path
    if moduleFilePath is None: moduleFilePath = __file__
    return str(Path(moduleFilePath).resolve().parents[1])

def getLibPath(moduleFilePath=None):
    from pathlib import Path
    if moduleFilePath is None: moduleFilePath = __file__
    return str(Path(moduleFilePath).resolve().parents[3])

def parseInstallPathPrefix(*args):
    import re
    prefix = sys.prefix # default
    for c, i in enumerate(args):
        if re.compile('--prefix=').search(i) is not None:
            prefix = i[9:] # setup
            break
        elif re.compile('prefix=').search(i) is not None:
            prefix = i[7:] # setup
            break
        elif re.compile('--prefix').search(i) is not None:
            prefix = args[c+1] # pip
            break
    return prefix

def getInstallPathSuffix(type=0):
    # if type=0, return a string, else a dict
    from pathlib import Path
    import site
    p = Path(site.getsitepackages()[0])
    lib = p.parents[1]
    libPath = (
        Path("local") / lib.name
        if lib.parent.name == "local" else Path(lib.name)
    )
    if type == 0:
        # [local/]lib/python3.12/site-packages'
        return str(libPath / p.parent.name / p.name)
    else:
        # {'lib': '[local/]lib', 'pyversion': 'python3.12', 'site': 'site-packages'}
        return {
            "lib": str(libPath),
            "pyversion": p.parent.name,
            "site": p.name
        }

#=============================================================================
# Return the buildInfo dictionary
#=============================================================================
def getBuildInfoDict(moduleFilePath=None):
    if moduleFilePath is None: moduleFilePath = __file__
    distDir = os.path.dirname(moduleFilePath)
    filename = os.path.join(distDir, "buildInfo.json")
    try:
        with open(filename, "r", encoding="utf-8") as f:
            buildInfo = json.load(f)
    except OSError as e:
        raise OSError(f"Cannot read file {filename}.") from e
    return buildInfo

#==============================================================================
# Functions returning the names of the remote repo & branch and the commit hash
#==============================================================================
def getGitOrigin(cassiopeeIncDir=None):
    if cassiopeeIncDir is None:
        buildInfo = getBuildInfoDict()
        return buildInfo.get("gitOrigin", "unknown")
    else:
        if not shutil.which("git"):
            return "unknown"
        try:
            return subprocess.check_output(
                ["git", "-C", cassiopeeIncDir,
                    "config", "--get", "remote.origin.url"],
                stderr=subprocess.DEVNULL,
                text=True
            ).strip()
        except Exception:
            return "unknown"

def getGitBranch(cassiopeeIncDir=None):
    if cassiopeeIncDir is None:
        buildInfo = getBuildInfoDict()
        return buildInfo.get("gitBranch", "unknown")
    else:
        if not shutil.which("git"):
            return "unknown"
        try:
            return subprocess.check_output(
                ["git", "-C", cassiopeeIncDir, "rev-parse", "--abbrev-ref", "HEAD"],
                stderr=subprocess.DEVNULL,
                text=True
            ).strip()
        except Exception:
            return "unknown"

def getGitHash(cassiopeeIncDir=None):
    if cassiopeeIncDir is None:
        buildInfo = getBuildInfoDict()
        return buildInfo.get("gitHash", "unknown")
    else:
        if not shutil.which("git"):
            return "unknown"
        try:
            return subprocess.check_output(
                ["git", "-C", cassiopeeIncDir, "rev-parse", "--short", "HEAD"],
                stderr=subprocess.DEVNULL,
                text=True
            ).strip()
        except Exception:
            return "unknown"

def getPyprojectLicenseOptions():
    import setuptools
    licenseDict = {"license_files": ["LICENSE"]}
    if int(setuptools.__version__.split(".", 1)[0]) >= 77:
        try:
            import packaging.licenses
        except ImportError:
            licenseDict["license"] = "LGPLv3"
        else:
            licenseDict["license_expression"] = "LGPL-3.0-or-later"
    else:
        licenseDict["license"] = "LGPLv3"
    return licenseDict

#=============================================================================
# nom de l'egg cree par setup tools
#=============================================================================
def getEggModuleDirName(moduleName, version):
    import platform
    pversion = sys.version_info
    #mod = __import__(moduleName)
    fullName = moduleName+'-'+version+'-py%d.%d'%(pversion[0],pversion[1])+'-'+platform.system().lower()+'-'+platform.processor()+'.egg'
    return fullName

#==============================================================================
# Write env files
# Directement dans le repertoire d'installation
#==============================================================================
def writeEnvs(installPath, libPath):
    env = os.environ
    cassiopee = env.get('CASSIOPEE', '')
    elsaprod = env.get('ELSAPROD', '')
    envPath = os.path.dirname(libPath)
    cmdPath = envPath
    if "/local/lib" in libPath:  # Ubuntu
        envPath = os.path.dirname(envPath)
    installLD = os.getenv('LD_LIBRARY_PATH')

    # max cores
    try:
        import multiprocessing
        mt = multiprocessing.cpu_count()
    except: mt = 1

    # sh ou bash
    # usage: source $CASSIOPEE/Dist/bin/$ELSAPROD/env_Cassiopee.sh
    os.makedirs(envPath, exist_ok=True)
    filename = os.path.join(envPath, "env_Cassiopee.sh")
    with open(filename, 'w') as p:
        p.write("ulimit -s unlimited\n")
        if cassiopee != '': p.write("export CASSIOPEE=%s\n"%cassiopee)
        if elsaprod != '': p.write("export ELSAPROD=%s\n"%elsaprod)
        p.write("export OMP_NUM_THREADS=%d\n"%mt)
        p.write("export PATH=%s:%s/bin:$PATH\n"%(cmdPath,cmdPath))
        p.write("if [ \"$PYTHONPATH\" = \"\" ]; then\n")
        p.write("      export PYTHONPATH=%s\n"%installPath)
        p.write("else\n")
        p.write("      export PYTHONPATH=%s:$PYTHONPATH\n"%installPath)
        p.write("fi\n")
        if installLD is None:
            p.write("if [ \"$LD_LIBRARY_PATH\" = \"\" ]; then\n")
            p.write("      export LD_LIBRARY_PATH=%s\n"%libPath)
            p.write("else\n")
            p.write("      export LD_LIBRARY_PATH=%s:$LD_LIBRARY_PATH\n"%libPath)
            p.write("fi\n")
        else:
            p.write("if [ \"$LD_LIBRARY_PATH\" = \"\" ]; then\n")
            p.write("      export LD_LIBRARY_PATH=%s:%s\n"%(libPath,installLD))
            p.write("else\n")
            p.write("      export LD_LIBRARY_PATH=%s:%s:$LD_LIBRARY_PATH\n"%(libPath,installLD))
            p.write("fi\n")

    # csh ou tcsh
    # usage: source $CASSIOPEE/Dist/bin/ELSAPROD/env_Cassiopee.csh
    filename = os.path.join(envPath, "env_Cassiopee.csh")
    with open(filename, 'w') as p:
        p.write("limit stacksize unlimited\n")
        if cassiopee != '': p.write("setenv CASSIOPEE %s\n"%cassiopee)
        if elsaprod != '': p.write("setenv ELSAPROD %s\n"%elsaprod)
        p.write("setenv OMP_NUM_THREADS %d\n"%mt)
        p.write("set path=(%s %s/bin $path)\n"%(cmdPath,cmdPath))
        p.write("if ($?PYTHONPATH == 0) then\n")
        p.write("     setenv PYTHONPATH %s\n"%installPath)
        p.write("else\n")
        p.write("     setenv PYTHONPATH %s:$PYTHONPATH\n"%installPath)
        p.write("endif\n")
        if installLD is None:
            p.write("if ($?LD_LIBRARY_PATH == 0) then\n")
            p.write("     setenv LD_LIBRARY_PATH %s\n"%libPath)
            p.write("else\n")
            p.write("     setenv LD_LIBRARY_PATH %s:$LD_LIBRARY_PATH\n"%libPath)
            p.write("endif\n")
        else:
            p.write("if ($?LD_LIBRARY_PATH == 0) then\n")
            p.write("     setenv LD_LIBRARY_PATH %s:%s\n"%(libPath,installLD))
            p.write("else\n")
            p.write("     setenv LD_LIBRARY_PATH %s:%s:$LD_LIBRARY_PATH\n"%(libPath,installLD))
            p.write("endif\n")

    # bat
    filename = os.path.join(envPath, "env_Cassiopee.bat")
    with open(filename, 'w') as p:
        p.write("path = "+libPath+";"+cmdPath+"%PATH%\n")
        p.write("set PYTHONPATH="+installPath+";%PYTHONPATH%\n")
        p.write("set OMP_NUM_THREADS=%NUMBER_OF_PROCESSORS%\n")

    # module
    # usage: module use $CASSIOPEE/Dist
    # module load cassiopee
    filename = os.path.join(envPath, "mod_cassiopee")
    with open(filename, 'w') as p:
        p.write("#%Module1.0#####################################################################\n")
        p.write("##\n")
        p.write("## CASSIOPEE\n")
        p.write("##\n")
        p.write("module-whatis   \"Set the environment for using Cassiopee\"\n")
        if cassiopee != '': p.write("setenv CASSIOPEE %s\n"%cassiopee)
        if elsaprod != '': p.write("setenv ELSAPROD %s\n"%elsaprod)
        p.write("setenv OMP_NUM_THREADS %d\n"%mt)
        p.write("prepend-path PATH %s\n"%cmdPath)
        p.write("prepend-path PATH %s/bin\n"%cmdPath)
        p.write("prepend-path PYTHONPATH %s\n"%installPath)
        if installLD is not None:
            p.write("prepend-path LD_LIBRARY_PATH %s\n"%installLD)
        p.write("prepend-path LD_LIBRARY_PATH %s\n"%libPath)

#==============================================================================
# Write setup.cfg en fonction du compilateur C++ (si different de None)
# setup.cfg est utilise par setup de python pour choisir le compilo.
#==============================================================================
def writeSetupCfg():
    Cppcompiler = getCompiler("Cpp")
    mySystem = getSystem()

    # Windows + mingw
    if mySystem[0] == 'mingw' and mySystem[1] == '32':
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=mingw32\n')
        p.close(); return
    if mySystem[0] == 'mingw' and mySystem[1] == '64':
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=mingw32\n')
        p.close(); return

    # Unix
    if Cppcompiler is None or Cppcompiler == "":
        a = os.access("./setup.cfg", os.F_OK)
        if a: os.remove("./setup.cfg")
    elif Cppcompiler == 'icc' or Cppcompiler == 'icpc':
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=unix\n')
        p.close()
    elif Cppcompiler == 'icx' or Cppcompiler == 'icpx':
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=unix\n')
        p.close()
    elif Cppcompiler == 'gcc' or Cppcompiler == 'g++':
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=unix\n')
        p.close()
    elif Cppcompiler == 'pgcc' or Cppcompiler == 'pgc++':
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=unix\n')
        p.close()
    elif Cppcompiler == 'nvc' or Cppcompiler == 'nvc++':
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=unix\n')
        p.close()
    elif Cppcompiler == 'craycc' or Cppcompiler == 'craycxx':
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=unix\n')
        p.close()
    elif Cppcompiler == 'cc' or Cppcompiler == 'cc':
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=unix\n')
        p.close()
    elif Cppcompiler == 'clang' or Cppcompiler == 'clang++':
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=unix\n')
        p.close()
    else:
        p = open("./setup.cfg", 'w')
        p.write('[build_ext]\ncompiler=%s\n'%Cppcompiler)
        p.close()

#==============================================================================
# Retourne le compilo c, c++ et ses options tels que definis dans distutils
# ou dans installBase.json / $CASSIOPEE/etc/installBaseUser.json
#==============================================================================
def getDistUtilsCompilers():
    from setuptools._distutils import sysconfig
    Cppcompiler = getCompiler("Cpp")

    vars = sysconfig.get_config_vars('CC', 'CXX', 'OPT',
                                     'BASECFLAGS', 'CCSHARED',
                                     'LDSHARED', 'SO')
    for i, v in enumerate(vars):
        if v is None: vars[i] = ""

    if Cppcompiler is not None and Cppcompiler != '':
        if Cppcompiler == 'clang':
            vars[0] = Cppcompiler; vars[1] = Cppcompiler.replace('clang', 'clang++')
        elif Cppcompiler == 'clang++':
            vars[0] = Cppcompiler.replace('clang++', 'clang'); vars[1] = Cppcompiler

        elif Cppcompiler == 'pgcc':
            vars[0] = Cppcompiler; vars[1] = Cppcompiler.replace('pgcc', 'pgc++')
        elif Cppcompiler == 'pgc++':
            vars[0] = Cppcompiler.replace('pgc++', 'pgcc'); vars[1] = Cppcompiler

        elif Cppcompiler == 'craycc':
            vars[0] = Cppcompiler; vars[1] = Cppcompiler.replace('craycc', 'craycxx')
        elif Cppcompiler == 'craycxx':
            vars[0] = Cppcompiler.replace('craycxx', 'craycc'); vars[1] = Cppcompiler

        elif Cppcompiler == 'cc':
            vars[0] = Cppcompiler; vars[1] = Cppcompiler

        elif Cppcompiler == 'nvc':
            vars[0] = Cppcompiler; vars[1] = Cppcompiler.replace('nvc', 'nvc++')
        elif Cppcompiler == 'nvc++':
            vars[0] = Cppcompiler.replace('nvc++', 'nvc'); vars[1] = Cppcompiler

        elif Cppcompiler.find('g++') != -1: # g++-version + mingw-g++-version
            vars[0] = Cppcompiler.replace('g++', 'gcc'); vars[1] = Cppcompiler
        elif Cppcompiler.find('gcc') != -1:
            vars[0] = Cppcompiler; vars[1] = Cppcompiler.replace('gcc', 'g++')

        elif Cppcompiler == 'icpc':
            vars[0] = Cppcompiler.replace('icpc', 'icc'); vars[1] = Cppcompiler
        elif Cppcompiler == 'icc':
            vars[0] = Cppcompiler; vars[1] = Cppcompiler.replace('icc', 'icpc')

        elif Cppcompiler == 'icpx':
            vars[0] = Cppcompiler.replace('icpx', 'icx'); vars[1] = Cppcompiler
        elif Cppcompiler == 'icx':
            vars[0] = Cppcompiler; vars[1] = Cppcompiler.replace('icx', 'icpx')
        else:
            print("Warning: getDistUtilsCompilers: unknown compiler set in "
                  f"installBase.json ({Cppcompiler})")

    cc, cxx, opt, basecflags, ccshared, ldshared, so_ext = vars
    cc = cc.split(' ')[0] # enleve les options si mises dans cc
    cxx = cxx.split(' ')[0]
    return (cc, cxx, opt, basecflags, ccshared, ldshared, so_ext)

#==============================================================================
# Retourne le pre-processeur utilise pour les fichiers fortrans
#==============================================================================
def getPP():
    Cppcompiler = getCompiler("Cpp")
    sizes = '-DREAL_E="REAL*8"'
    if EDOUBLEINT(): sizes += ' -DINTEGER_E="INTEGER*8"'
    else: sizes += ' -DINTEGER_E="INTEGER*4"'
    if GDOUBLEINT(): sizes += ' -DINTEGER_G="INTEGER*8"'
    else: sizes += ' -DINTEGER_G="INTEGER*4"'
    sizes += ' -DINTEGER_L="INTEGER*4"'
    if Cppcompiler == 'icl.exe': PP = 'fpp.exe '+sizes+' \\I'
    elif Cppcompiler == "x86_64-w64-mingw32-gcc":
        PP = 'x86_64-w64-mingw32-cpp -P -traditional %s -I'%sizes
    else: PP = 'cpp -P -traditional %s -I'%sizes
    return PP

#==============================================================================
# Retourne l'achiveur pour faire les librairies statiques
#==============================================================================
def getAR():
    Cppcompiler = getCompiler("Cpp")
    if Cppcompiler == "icl.exe": return 'ar.exe '
    elif Cppcompiler == "x86_64-w64-mingw32-gcc":
        return 'x86_64-w64-mingw32-ar'
    else: return 'ar'

#==============================================================================
# Retourne le prefix pour le repertoire ou on stocke les modules f90
#==============================================================================
def getFortranModDirPrefix():
    f90compiler = getFromConfigDict("f90compiler", "gfortran")
    if f90compiler == 'ifort': return '-module'
    elif f90compiler == 'ifort.exe': return '-module'
    elif f90compiler == 'ifort': return '-module'
    elif f90compiler == 'gfortran': return '-J'
    elif f90compiler == 'g95': return '-fmod'
    else: return ''

#==============================================================================
# Retourne 1 si oui
#==============================================================================
def useOMP():
    useOMP = getFromConfigDict("useOMP", True)
    return int(useOMP)

#==============================================================================
# Retourne 1 si on produit des librairies statiques
#==============================================================================
def useStatic():
    useStatic = getFromConfigDict("useStatic", False)
    return int(useStatic)

#==============================================================================
# Retourne 1 si on dispose de cuda
#==============================================================================
def useCuda():
    useCuda = getFromConfigDict("useCuda", False)
    return int(useCuda)

#==============================================================================
# Retourne les versions des compilateurs
#==============================================================================
def getVersion(compiler):
    major = 0; minor = 0
    cmd = [compiler, '--version']
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE)
    out = ''
    while True:
        line = proc.stdout.readline().decode()
        if line != '': out += line
        else: break
    out = out.split('\n')
    out = out[0]
    out = out.split(' ')
    for i in out:
        isVersion = i.split('.')
        if len(isVersion)>1: # maybe
            try:
                major = int(isVersion[0])
                minor = int(isVersion[1])
                break
            except: continue
    return (major, minor)

def getCppVersion():
    Cppcompiler = getCompiler("Cpp")
    return getVersion(Cppcompiler)

def getForVersion():
    f77compiler = getCompiler("f77")
    return getVersion(f77compiler)

#=============================================================================
# Retourne le nbre de lignes du cache
# Se base sur l'option du compilateur C si elle contient -DCACHELINE=XX
#==============================================================================
def getCacheLine():
    opts = getCppArgs()
    for i in opts:
        if i[0:11] == '-DCACHELINE':
            val = int(i[12:]); return val
    return 1

#=============================================================================
# Retourne le niveau de vectorisation simd
# Se base sur l'option du compilateur C si elle contient -DSIMD=XX
#==============================================================================
def getSimd():
    opts = getCppArgs()
    for i in opts:
        if i[0:6] == '-DSIMD':
            val = i[7:]; return val
    return 1

# Retourne les options SIMD pour les compilateurs
# Se base sur les options precedentes qui doivent contenir -DSIMD
def getSimdOptions():
    Cppcompiler = getCompiler("Cpp")
    if Cppcompiler is None: return []
    options = getCppAdditionalOptions()
    simd = ''
    for i in options:
        if i[0:6] == '-DSIMD':
            simd = i[7:]; break
    opts = []
    if Cppcompiler.startswith("icpc") or Cppcompiler.startswith("icc") or Cppcompiler.startswith("icx"):
        if   simd == 'SSE4.2'  : opts += ['-xSSE4.2']
        elif simd == 'AVX2'    : opts += ['-xCORE-AVX2']
        elif simd == 'AVX512'  : opts += ['-xCORE-AVX512']
        elif simd == 'MIC'     : opts += ['-xMIC-AVX512']
        elif simd == 'AVX2P512': opts += ['-axCORE-AVX2,CORE-AVX512']
        elif simd == 'XHOST'   : opts += ['-xHost']
    elif Cppcompiler.startswith("gcc") or Cppcompiler.startswith("g++") or \
            Cppcompiler.startswith("clang") or Cppcompiler.startswith("clang++"):
        if   simd == 'SSE4.2'  : opts += ['-msse4.2']
        elif simd == 'AVX2'    : opts += ['-mavx2']
        elif simd == 'AVX512'  : opts += ['-mavx512f']
        elif simd == 'MIC'     : opts += ['-mavx512er']
        elif simd == 'AVX2P512': opts += ['-mavx512f']
    return opts

# Retourne True si opt est une option Simd
def isSimd(opt):
    if opt[0:7] == '-xCORE-': return True
    if opt[0:7] == '-axCORE': return True
    if opt[0:6] == '-xMIC-' : return True
    if opt[0:6] == '-xHost' : return True
    if opt[0:5] == '-mavx'  : return True
    return False

#=============================================================================
# Retourne le nbre de socket du noeud
# Se base sur l'option du compilateur C si elle contient -DNB_SOCKET=XX
#==============================================================================
def getNbSocket():
    opts = getCppArgs()
    for i in opts:
        if i[0:11] == '-DNB_SOCKET':
            val = int(i[12:]); return val
    return 1

#==============================================================================
# Retourne le nbre de coeur physique par socket
# Se base sur l'option du compilateur C si elle contient -DCORE_PER_SOCK=XX
#==============================================================================
def getCorePerSocket():
    opts = getCppArgs()
    for i in opts:
        if i[0:15] == '-DCORE_PER_SOCK':
            val = int(i[16:]); return val
    return 1

#==============================================================================
# Fonction interne a getFilesOfExt
#==============================================================================
def scanext(args, dir, file):
    givenExts = args[0]
    ret = args[1]
    for f in file:
        root, ext = os.path.splitext(f)
        tot = '%s/%s'%(dir,f)
        t = os.path.islink(tot)
        m = True
        if f[len(f)-1] == '~' : m = False
        if 'build' in tot: m = False
        if '.svn' in tot: m = False
        if 'Stubs' in tot: m = False
        if 'test' in tot: m = False
        if 'EXEMPLES' in tot: m = False
        if ext in givenExts and not t and m:
            ret.append(tot)

#==============================================================================
# Parcours un repertoire a la recherche des fichiers d'une certaine extension
# Ex: getFilesOfExt('Converter', ['.cpp'])
#==============================================================================
def getFilesOfExt(rootdir, givenExts):
    ret = []
    for root, _, files in os.walk(rootdir):
        for filename in files:
            if filename.endswith(tuple(givenExts)):
                ret.append(os.path.join(root, filename))
    return ret

#==============================================================================
# Sort a file list to solve the dependance to "use module" for fortran90
#==============================================================================
def sortFileListByUse(files):
    # Calcul du nombre de USE et le nom des modules utilises
    nbs = {}; mods = {}; defmods = {}
    for f in files:
        nb = 0
        fh = open(f, 'r')
        d = fh.read()
        fh.close()
        d = d.splitlines()
        mod = []; defmod = []
        for j in d:
            tr = j[0:]; tr = tr.lstrip(); tr1 = tr[0:3]
            if tr1 == 'use' or tr1 == 'USE':
                tr2 = tr[3:]; tr2 = tr2.lstrip()
                tr2 = tr2.split(' ')
                tr2 = tr2[0]
                tr2 = tr2.split(',')
                tr2 = tr2[0]
                tr2 = tr2.split('!')
                tr2 = tr2[0]
                if tr2 not in mod:
                    mod.append(tr2)
                    nb += 1
            tr3 = tr[0:6]
            if tr3 == 'module' or tr3 == 'MODULE':
                tr2 = tr[6:]; tr2 = tr2.lstrip()
                tr2 = tr2.split(' ')
                tr2 = tr2[0]
                tr2 = tr2.split(',')
                tr2 = tr2[0]
                tr2 = tr2.split('!')
                tr2 = tr2[0]
                defmod.append(tr2)
        nbs[f] = nb
        mods[f] = mod
        defmods[f] = defmod

    # tri
    files = sorted(files, key=lambda x: nbs[x])

    out = []
    lf0 = 0
    lf = len(files)

    while lf-lf0 != 0:
        lf0 = lf
        # selectionne les fichiers a 0 dependance
        c = 0
        for f in files:
            if nbs[f] > 0: break
            c += 1

        l0 = files[0:c]
        out += l0
        files = files[c:]
        lf = len(files)

        # remplace les 0 use
        for f in files:
            for l in l0:
                for j in defmods[l]:
                    if j in mods[f]:
                        nbs[f] -= 1; mods[f].remove(j)
        # tri
        files = sorted(files, key=lambda x: nbs[x])
    if lf > 0: out += files
    #print('MODULES')
    #for f in out:
    #    if len(defmods[f])>0: print(f, defmods[f], nbs[f], '->', mods[f])
    return out

#==============================================================================
# Retourne les options additionelles des compilos definies dans config
#==============================================================================
def getCompiler(language):
    return getFromConfigDict(language + "compiler", None)

def getCppCompiler():
    return getCompiler("Cpp")

def getf77Compiler():
    return getCompiler("f77")

def getAdditionalOptions(language):
    return getFromConfigDict(language + "AdditionalOptions", []).copy()

def getCppAdditionalOptions():
    return getAdditionalOptions("Cpp")

def getf77AdditionalOptions():
    return getAdditionalOptions("f77")

def getNvccAdditionalOptions():
    return getAdditionalOptions("Nvcc")

def getAdditionalLibs():
    return getFromConfigDict("additionalLibs", []).copy()

def getAdditionalLibPaths():
    return getFromConfigDict("additionalLibPaths", []).copy()

def getAdditionalIncludePaths():
    return getFromConfigDict("additionalIncludePaths", []).copy()

#==============================================================================
# Retourne les arguments pour le compilateur C (utilise aussi pour Cpp)
#==============================================================================
def getCArgs():
    Cppcompiler = getCompiler("Cpp")
    if Cppcompiler is None: return []
    useOMP = getFromConfigDict("useOMP", True)
    useStatic = getFromConfigDict("useStatic", False)
    useCuda = getFromConfigDict("useCuda", False)
    simdOptions = getSimdOptions()

    mySystem = getSystem()
    compiler = Cppcompiler.split('/')
    l = len(compiler)-1
    Cppcompiler = compiler[l]
    options = getCppAdditionalOptions()
    if EDOUBLEINT(): options += ['-DE_DOUBLEINT']
    if GDOUBLEINT(): options += ['-DG_DOUBLEINT']
    if Cppcompiler == "icpc" or Cppcompiler == "icc":
        v = getCppVersion()
        if DEBUG():
            options += ['-g', '-O0', '-wd47', '-wd1224', '-fp-trap=divzero,overflow,invalid']
        else: options += ['-DNDEBUG', '-O2', '-wd47', '-wd1224']

        # hack pour intel 19
        if v[0] == 19:
            for c, o in enumerate(options):
                if o == '-O2': options[c] = '-O1'

        if v[0] < 15:
            options += ['-fp-speculation=strict']
        else:
            options += ['-fp-model=precise'] # modif 2.6
        if useOMP == 1:
            if v[0] < 15: options += ['-openmp']
            else: options += ['-qopenmp']
        if useStatic == 1: options += ['-static']
        else: options += ['-fPIC']
        options += simdOptions
        return options
    elif Cppcompiler.startswith("gcc") or Cppcompiler.startswith("g++"):
        if DEBUG():
            options += ['-g', '-O0', '-Wall', '-pedantic', '-D_GLIBCXX_DEBUG_PEDANTIC']
            options += ['-ggdb']
            if mySystem[0] != 'mingw': # no asan on mingw
                options += ['-fsanitize=address']
                #options += ['-fsanitize=thread']
        else: options += ['-DNDEBUG', '-O3', '-Wall', '-Werror=return-type']
        if useOMP == 1: options += ['-fopenmp']
        if useStatic == 1: options += ['--static', '-static-libstdc++', '-static-libgcc']
        else: options += ['-fPIC']
        if mySystem[0] == 'mingw' and mySystem[1] == '32':
            options.remove('-fPIC')
            options += ['-large-address-aware']
        options += simdOptions
        return options
    elif Cppcompiler == "icl.exe":
        options += ['/EHsc', '/MT']
        if useOMP == 1: options += ['/Qopenmp']
        return options
    elif Cppcompiler == "icx" or Cppcompiler == "icpx":
        if DEBUG(): options += ['-g', '-O0', '-fp-trap=divzero,overflow,invalid']
        else: options += ['-DNDEBUG', '-O2',]
        options += ['-fp-model=precise'] # existe encore?
        if useOMP == 1: options += ['-qopenmp']
        if useStatic == 1: options += ['-static']
        else: options += ['-fPIC']
        options += simdOptions
        return options
    elif Cppcompiler == "pgcc" or Cppcompiler == "pgc++":
        if DEBUG(): options += ['-g', '-O0']
        else: options += ['-DNDEBUG', '-O3']
        if useOMP == 1: options += ['-mp=multicore']
        else: options += ['-nomp']
        if useStatic == 1: options += []
        else: options += ['-fPIC']
        options += simdOptions
        if useCuda: options += ['-acc=gpu', '-Minfo:accel']
        return options
    elif Cppcompiler == "nvc" or Cppcompiler == "nvc++":
        if DEBUG(): options += ['-g', '-O0']
        else: options += ['-DNDEBUG', '-O3']
        if useOMP == 1: options += ['-mp=multicore']
        else: options += ['-nomp']
        if useStatic == 1: options += ['-static']
        else: options += ['-fPIC']
        options += simdOptions
        if useCuda: options += ['-acc=gpu', '-Minfo:accel']
        return options
    elif Cppcompiler == "x86_64-w64-mingw32-gcc" or Cppcompiler == "x86_64-w64-mingw32-g++":
        options += ['-DMS_WIN64', '-fpermissive', '-D__USE_MINGW_ANSI_STDIO=1']
        if DEBUG(): options += ['-g', 'O0', '-D_GLIBCXX_DEBUG_PEDANTIC']
        else: options += ['-DNDEBUG', '-O3']
        if useOMP == 1: options += ['-fopenmp']
        if useStatic == 1: options += ['--static', '-static-libstdc++', '-static-libgcc']
        else: options += ['-fPIC']
        options += simdOptions
        return options
    elif Cppcompiler == "clang" or Cppcompiler == "clang++":
        if DEBUG(): options += ['-g', '-O0', '-Wall', '-D_GLIBCXX_DEBUG_PEDANTIC']
        else: options += ['-DNDEBUG', '-O3', '-Wall']
        if useOMP == 1:
            # Apple clang on Darwin does not support -fopenmp directly,
            # it must be passed via -Xclang to use libomp from homebrew
            if mySystem[0] == 'Darwin': options += ['-Xclang', '-fopenmp']
            else: options += ['-fopenmp']
        if useStatic == 1: options += ['--static', '-static-libstdc++', '-static-libgcc']
        else: options += ['-fPIC']
        options += simdOptions
        return options
    elif Cppcompiler == "craycc" or Cppcompiler == "craycxx":
        if DEBUG(): options += ['-g', '-O0', '-Wall', '-D_GLIBCXX_DEBUG_PEDANTIC']
        else: options += ['-DNDEBUG', '-O3', '-Wall']
        if useOMP == 1: options += ['-fopenmp']
        if useStatic == 1: options += ['--static', '-static-libstdc++', '-static-libgcc']
        else: options += ['-fPIC']
        options += simdOptions
        return options
    elif Cppcompiler == "cc":
        if DEBUG(): options += ['-g', '-O0', '-Wall', '-D_GLIBCXX_DEBUG_PEDANTIC']
        else: options += ['-DNDEBUG', '-O3', '-Wall']
        if useOMP == 1: options += ['-fopenmp']
        if useStatic == 1: options += ['--static', '-static-libstdc++', '-static-libgcc']
        else: options += ['-fPIC']
        options += simdOptions
        return options
    else: return options

# Options pour le compilateur C++
def getCppArgs():
    opt = getCArgs()
    Cppcompiler = getCompiler("Cpp")
    if Cppcompiler == "icl.exe": opt += ["/std=c++11"]
    else: opt += ["-std=c++11"]
    return opt

#==============================================================================
# Retourne les arguments pour le compilateur Cuda
#==============================================================================
def getCudaArgs():
    options = getNvccAdditionalOptions()
    if DEBUG(): options += ['-g', '-O0']
    else: options += ['-DNDEBUG', '-O2']
    return options

#==============================================================================
# Retourne les arguments pour le compilateur Fortran
#==============================================================================
def getForArgs():
    f77compiler = getCompiler("f77")
    useOMP = getFromConfigDict("useOMP", True)
    useStatic = getFromConfigDict("useStatic", False)
    simdOptions = getSimdOptions()

    mySystem = getSystem()
    compiler = f77compiler.split('/')
    l = len(compiler)-1
    f77compiler = compiler[l]
    if f77compiler is None: return []
    options = getf77AdditionalOptions()
    if f77compiler == "gfortran":
        if DEBUG(): options += [
            '-Wall', '-g', '-O0', '-fbacktrace', '-fbounds-check',
            '-ffpe-trap=zero,overflow,invalid'
        ]
        else: options += ['-Wall', '-O3']
        if useOMP == 1: options += ['-fopenmp']
        if useStatic == 1: options += ['--static']
        else: options += ['-fPIC']
        if mySystem[0] == 'mingw' and mySystem[1] == '32':
            options.remove('-fPIC')
            options += ['-large-address-aware']
        options += simdOptions
        if EDOUBLEINT(): options += ['-fdefault-integer-8']
        options += ['-fdefault-real-8', '-fdefault-double-8']
        return options
    elif f77compiler == "ifort":
        if DEBUG(): options += ['-g', '-O0', '-CB', '-traceback', '-fpe0']
        else: options += ['-O3']
        v = getForVersion()
        if v[0] < 15: options += ['-fp-speculation=strict']
        else: options += ['-fp-model=precise']
        if useOMP == 1:
            v = getForVersion()
            if v[0] < 15: options += ['-openmp']
            else: options += ['-qopenmp']
        if useStatic == 1: options += ['-static']
        else: options += ['-fPIC']
        options += simdOptions
        if EDOUBLEINT(): options += ['-i8']
        options += ['-r8']
        return options
    elif f77compiler == "ifx":
        if DEBUG(): options += ['-g', '-O0', '-CB', '-fpe0']
        else: options += ['-O3']
        options += ['-fp-model=precise']
        if useOMP == 1: options += ['-qopenmp']
        if useStatic == 1: options += ['-static']
        else: options += ['-fPIC']
        options += simdOptions
        if EDOUBLEINT(): options += ['-i8']
        options += ['-r8']
        return options
    elif f77compiler == "pgfortran":
        if useStatic == 1: options += ['-static']
        else: options += ['-fPIC']
        if DEBUG(): options += ['-g', '-O0']
        else: options += ['-O3']
        if useOMP == 1: options += ['-mp=multicore']
        options += simdOptions
        if EDOUBLEINT(): options += ['-i8']
        options += ['-r8']
        return options
    elif f77compiler == "nvfortran":
        if useStatic == 1: options += ['-static']
        else: options += ['-fPIC']
        if DEBUG(): options += ['-g', '-O0']
        else: options += ['-O3']
        if useOMP == 1: options += ['-mp=multicore']
        options += simdOptions
        if EDOUBLEINT(): options += ['-i8']
        options += ['-r8']
        return options
    elif f77compiler == "x86_64-w64-mingw32-gfortran":
        if DEBUG(): options += ['-g', '-O0']
        else: options += ['-O3']
        if useOMP == 1: options += ['-fopenmp']
        if useStatic == 1: options += ['--static']
        else: options += ['-fPIC']
        options += simdOptions
        if EDOUBLEINT(): options += ['-fdefault-integer-8']
        options += ['-fdefault-real-8', '-fdefault-double-8']
        return options
    elif f77compiler == "ifort.exe":
        if useOMP == 1: return ['/names:lowercase', '/assume:underscore', '/Qopenmp']
        else: return ['/names:lowercase', '/assume:underscore']
    elif f77compiler == "crayftn":
        if useStatic == 1: options += ['-static']
        else: options += ['-fPIC']
        if DEBUG(): options += ['-g', '-O0']
        else: options += ['-O3']
        if useOMP == 1: options += ['-fopenmp']
        options += simdOptions
        if EDOUBLEINT(): options += ['-i8']
        options += ['-r8']
        return options
    elif f77compiler == "ftn":
        if useStatic == 1: options += ['-static']
        else: options += ['-fPIC']
        if DEBUG(): options += ['-g', '-O0']
        else: options += ['-O3']
        if useOMP == 1: options += ['-fopenmp']
        options += simdOptions
        if EDOUBLEINT(): options += ['-i8']
        options += ['-r8']
        return options
    elif f77compiler == "flang":
        if useStatic == 1: options += ['-static']
        else: options += ['-fPIC']
        if DEBUG(): options += ['-g', '-O0']
        else: options += ['-O3']
        if useOMP == 1: options += ['-fopenmp']
        options += simdOptions
        if EDOUBLEINT(): options += ['-fdefault-integer-8']
        options += ['-fdefault-real-8', '-fdefault-double-8']
        return options
    else: return options

#==============================================================================
# Retourne les arguments pour le linker
#==============================================================================
def getLinkArgs():
    Cppcompiler = getCompiler("Cpp")
    useOMP = getFromConfigDict("useOMP", True)
    useStatic = getFromConfigDict("useStatic", False)
    useCuda = getFromConfigDict("useCuda", False)

    out = []
    if Cppcompiler == 'gcc' or Cppcompiler == 'g++':
        if useStatic == 1: out += ['--static']
    elif Cppcompiler == 'icc' or Cppcompiler == 'icpc':
        if useStatic == 1: out += ['-static']
    elif Cppcompiler == 'icx' or Cppcompiler == 'icpx':
        if useStatic == 1: out += ['-static']
        else: out += ['-shared']
    elif Cppcompiler == "x86_64-w64-mingw32-gcc":
        if useStatic == 1: out += ['--static']
    elif Cppcompiler == 'pgcc' or Cppcompiler == 'pgc++':
        if useStatic == 1: out += ['-static']
        else: out += ['-shared']
        if useOMP == 1: out += ['-mp=multicore']
        if useCuda == 1: out += ['-acc=gpu', '-Minfo:accel']
    elif Cppcompiler == 'nvc' or Cppcompiler == 'nvc++':
        if useStatic == 1: out += ['-static']
        else: out += ['-shared']
        if useOMP == 1: out += ['-mp=multicore']
        if useCuda == 1: out += ['-acc=gpu', '-Minfo:accel']
    elif Cppcompiler == 'craycc' or Cppcompiler == 'craycxx':
        if useStatic == 1: out += ['-static']
        else: out += ['-shared']
        if useOMP == 1: out += ['-fopenmp']
    elif Cppcompiler == 'cc':
        if useStatic == 1: out += ['-static']
        else: out += ['-shared']
        if useOMP == 1: out += ['-fopenmp']
    elif Cppcompiler == 'clang' or Cppcompiler == 'clang++':
        if useStatic == 1: out += ['-static']
        else:
            if getSystem()[0] == 'Darwin':
                # on Darwin, Python's LDSHARED already passes -bundle
                pass
            else: out += ['-shared']
        if useOMP == 1:
            # Apple clang on Darwin does not support -fopenmp directly,
            # it must be passed via -Xclang to use libomp from homebrew
            if getSystem()[0] == 'Darwin': out += ['-Xclang', '-fopenmp']
            else: out += ['-fopenmp']
    return out

#=============================================================================
# Check PYTHONPATH
# Verifie que installPath est dans PYTHONPATH
#=============================================================================
def checkPythonPath(installPath):
    import re
    a = os.getenv("PYTHONPATH")
    if a is None:
        print('Warning: to use the module, please add: %s to your PYTHONPATH.'%installPath)
    else:
        if re.compile(installPath).search(a) is None:
            print('Warning: to use the module, please add: %s to your PYTHONPATH.'%installPath)

#=============================================================================
# Check LD_LIBRARY_PATH
#=============================================================================
def checkLdLibraryPath(libPath):
    import re
    a = os.getenv("LD_LIBRARY_PATH")
    b = os.getenv("LIBRARY_PATH")
    if a is None and b is None:
        print("Warning: to use the module, please add: %s to your "
              "LD_LIBRARY_PATH (unix) or PATH (windows)."%libPath)
    else:
        if a is not None: ret = a
        else: ret = b
        if re.compile(libPath).search(ret) is None:
            print("Warning: to use the module, please add: %s to your "
                  "LD_LIBRARY_PATH (unix) or PATH (windows)."%libPath)

#=============================================================================
# Check PYTHONPATH and LD_LIBRARY_PATH
#=============================================================================
def checkPaths(*args):
    prefix = parseInstallPathPrefix(*args)
    installPath = os.path.join(prefix, getInstallPathSuffix())
    libPath = os.path.dirname(os.path.dirname(installPath))
    checkPythonPath(installPath)
    checkLdLibraryPath(libPath)

#=============================================================================
# Check the correct installation of any module of Cassiopee or Fast
#=============================================================================
def checkModuleCassiopee(modname):
    try:
        import importlib
        module = importlib.import_module(modname)
        modInstallPath = os.path.abspath(module.__file__)
        buildInfo = getBuildInfoDict(modInstallPath)
        modIncDir = os.path.dirname(buildInfo["includePath"])
        modIncDir = os.path.join(modIncDir, modname, modname)
        modLibDir = getLibPath()
        version = getattr(module, "__version__", None)
        return version, modIncDir, modLibDir
    except (ImportError, ModuleNotFoundError) as e:
        raise ImportError(
            f"Error: {modname.lower()} library is required for the compilation "
            "of this module."
        ) from e

def checkModuleFast(modname):
    try:
        import importlib
        module = importlib.import_module(modname)
        modInstallPath = os.path.abspath(module.__file__)
        buildInfo = getBuildInfoDict(modInstallPath)
        modIncDir = os.path.dirname(buildInfo["includePath"])
        modIncDir = os.path.join(modIncDir, modname)
        modLibDir = getLibPath()
        version = getattr(module, "__version__", None)
        return version, modIncDir, modLibDir
    except (ImportError, ModuleNotFoundError) as e:
        raise ImportError(
            f"Error: {modname.lower()} library is required for the compilation "
            "of this module."
        ) from e

#=============================================================================
# Check for Cassiopee Kernel in Dist/ or Kernel/
# La prod de Cassiopee ne doit pas contenir mpi
#=============================================================================
def checkCassiopee():
    Cassiopee = False
    CassiopeeLibDir = ""
    CassiopeeIncDir = ""
    CassiopeeUseMpi = False # si le Kernel utilise mpi

    kvar = os.getenv("CASSIOPEE")
    pvar = os.getenv("ELSAPROD") # prod de Cassiopee
    if kvar is None:
        return (Cassiopee, CassiopeeIncDir, CassiopeeLibDir, CassiopeeUseMpi)
    if pvar is None:
        return (Cassiopee, CassiopeeIncDir, CassiopeeLibDir, CassiopeeUseMpi)

    # Cassiopee must exists and be installed
    # si Kernel existe, on l'utilise en priorite
    # sinon, on utilise Dist
    a1 = os.access(kvar+"/Kernel/include", os.F_OK)
    a2 = os.access(kvar+"/Kernel/lib/"+pvar+'/elsAc.so', os.F_OK)
    b1 = os.access(kvar+"/Dist/include", os.F_OK)
    b2 = os.access(kvar+"/Dist/bin/"+pvar+'/elsAc.so', os.F_OK)

    if a1 and a2:
        Cassiopee = True
        CassiopeeIncDir = kvar + "/Kernel/include"
        CassiopeeLibDir = kvar + "/Kernel/lib/" + pvar

    elif b1 and b2:
        Cassiopee = True
        CassiopeeIncDir = kvar + "/Dist/include"
        CassiopeeLibDir = kvar + "/Dist/bin/" + pvar

    if not Cassiopee: # essai avec une production mpi
        pvar = pvar.split('_')
        if len(pvar) >= 2:
            pvar = pvar[0]+'_mpi_'+pvar[1]
            a1 = os.access(kvar+"/Kernel/include", os.F_OK)
            a2 = os.access(kvar+"/Kernel/lib/"+pvar+'/elsAc.so', os.F_OK)
            b1 = os.access(kvar+"/Dist/include", os.F_OK)
            b2 = os.access(kvar+"/Dist/bin/"+pvar+'/elsAc.so', os.F_OK)
            if a1 and a2:
                Cassiopee = True
                CassiopeeUseMpi = True
                CassiopeeIncDir = kvar + "/Kernel/include"
                CassiopeeLibDir = kvar + "/Kernel/lib/" + pvar

            elif b1 and b2:
                Cassiopee = True
                CassiopeeUseMpi = True
                CassiopeeIncDir = kvar + "/Dist/include"
                CassiopeeLibDir = kvar + "/Dist/bin/" + pvar

    if Cassiopee:
        print('Info: Cassiopee Kernel detected at '+CassiopeeLibDir+'.')
        print('Info: .Cassiopee extension will be built.')

    return (Cassiopee, CassiopeeIncDir, CassiopeeLibDir, CassiopeeUseMpi)

#=============================================================================
# Check for elsA Kernel in Dist/ or Kernel/
#=============================================================================
def checkElsa():
    elsA = False
    elsALibDir = ""
    elsAIncDir = ""
    elsAUseMpi = False

    kvar = os.getenv("ELSA")
    if kvar is None: return (elsA, elsAIncDir, elsALibDir, elsAUseMpi)
    pvar = os.getenv("ELSAPROD")
    if pvar is None: return (elsA, elsAIncDir, elsALibDir, elsAUseMpi)

    a1 = os.access(kvar+"/Kernel/include", os.F_OK)
    a2 = os.access(kvar+"/Kernel/lib/"+pvar+'/elsA.x', os.F_OK)
    b1 = os.access(kvar+"/Dist/include", os.F_OK)
    b2 = os.access(kvar+"/Dist/bin/"+pvar+'/elsA.x', os.F_OK)
    if a1 and a2:
        elsA = True
        elsAIncDir = kvar + "/Kernel/include"
        elsALibDir = kvar + "/Kernel/lib/" + pvar

    elif b1 and b2:
        elsA = True
        elsAIncDir = kvar + "/Dist/include"
        elsALibDir = kvar + "/Dist/bin/" + pvar

    if not elsA: # essai avec une production mpi
        pvar = pvar.split('_')
        if len(pvar) >= 2:
            pvar = pvar[0]+'_mpi_'+pvar[1]
            a1 = os.access(kvar+"/Kernel/include", os.F_OK)
            a2 = os.access(kvar+"/Kernel/lib/"+pvar+'/elsA.x', os.F_OK)
            b1 = os.access(kvar+"/Dist/include", os.F_OK)
            b2 = os.access(kvar+"/Dist/bin/"+pvar+'/elsAc.x', os.F_OK)
            if a1 and a2:
                elsA = True
                elsAUseMpi = True
                elsAIncDir = kvar + "/Kernel/include"
                elsALibDir = kvar + "/Kernel/lib/" + pvar

            elif b1 and b2:
                elsA = True
                elsAUseMpi = True
                elsAIncDir = kvar + "/Dist/include"
                elsALibDir = kvar + "/Dist/bin/" + pvar

    if elsA:
        print('Info: elsA Kernel detected at '+elsALibDir+'.')
        print('Info: .Elsa extension will be built.')
    return (elsA, elsAIncDir, elsALibDir, elsAUseMpi)

#=============================================================================
# Check for GL (libGL)
# additionalPaths: chemins d'installation non standards: ['/home/toto',...]
#=============================================================================
def checkGL():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    l = checkLibFile__('libGL.so', additionalLibPaths)
    i = checkIncFile__('GL/gl.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: openGL detected at '+l+'.')
        return (True, i, l)
    else:
        print('Info: openGL or GL/gl.h was not found on your system.')
        return (False, '', '')

#=============================================================================
# Check for Glut (libglut)
# additionalPaths: chemins d'installation non standards: ['/home/toto',...]
#=============================================================================
def checkGlut():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    l = checkLibFile__('libglut.so', additionalLibPaths)
    if l is None:
        l = checkLibFile__('libfreeglut.so', additionalLibPaths)
    i = checkIncFile__('GL/glut.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: glut detected at '+l+'.')
        return (True, i, l)
    else:
        print('Info: libglut or GL/glut.h was not found on your system.')
        return (False, '', '')

#=============================================================================
# Check for Glew (libglew)
# additionalPaths: chemins d'installation non standards: ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkGlew():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    l = checkLibFile__('libGLEW.so', additionalLibPaths)
    if l is None:
        l = checkLibFile__('libglew32.so', additionalLibPaths)
    i = checkIncFile__('GL/glew.h', additionalIncludePaths)

    if i is not None and l is not None:
        print('Info: glew detected at '+l+'.')
        return (True, i, l)
    else:
        print('Info: libglew or GL/glew.h was not found on your system. No shader support for CPlot.')
        return (False, '', '')

#=============================================================================
# Check for osmesa (offline rendering)
# additionalPaths: chemins d'installation non standards: ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkOSMesa():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    libname = 'OSMesa'
    l = checkLibFile__('libOSMesa.so', additionalLibPaths)
    if l is None:
        l = checkLibFile__('libosmesa.so', additionalLibPaths)
        if l is not None: libname = 'osmesa'
    i = checkIncFile__('GL/osmesa.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: libOSmesa detected at %s.'%l)
        return (True, i, l, libname)
    elif l is None and i is not None:
        print('Info: libOSMesa was not found on your system. No OSMESA offscreen support for CPlot.')
        return (False, i, l, libname)
    elif l is not None and i is None:
        print('Info: GL/osmesa.h was not found on your system. No OSMESA offscreen support for CPlot.')
        return (False, i, l, libname)
    else:
        print('Info: libOSMesa and GL/osmesa.h was not found on your system. No OSMESA offscreen support for CPlot.')
        return (False, i, l, libname)

#=============================================================================
# Check for adolc (automatic differentiation)
# additionalPaths: chemins d'installation non standards: ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkAdolc():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    libname = 'adolc'
    l = checkLibFile__('libadolc.so', additionalLibPaths)

    i = checkIncFile__('adolc/adolc.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: libadolc detected at %s.'%l)
        return (True, i, l, libname)
    elif l is None and i is not None:
        print('Info: libadolc was not found on your system. No AD support.')
        return (False, i, l, libname)
    elif l is not None and i is None:
        print('Info: adolc/adolc.h was not found on your system. No AD support.')
        return (False, i, l, libname)
    else:
        print('Info: libadolc and adolc/adolc.h was not found on your system. No AD support.')
        return (False, i, l, libname)

#=============================================================================
# Check for OCC/OCE (open cascade classic or community edition)
# additionalPaths: chemins d'installation non standards: ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkOCC():
    #print("INFO: dependance to OCC/OCE STUBED.")
    #return (False, None, None)
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    l = checkLibFile__('libTKernel.so', additionalLibPaths)
    i = checkIncFile__('oce/TopTools.hxx', additionalIncludePaths)
    if i is not None: i = i+'/oce'
    if i is None:
        i = checkIncFile__('opencascade/TopTools.hxx', additionalIncludePaths)
        if i is not None: i = i+'/opencascade'
    if i is not None and l is not None:
        print('Info: opencascade detected at %s.'%l)
        return (True, i, l)
    else:
        # On n'affiche pas ici le message, car il peut y avoir un installation locale de OCC/OCE
        #print('Info: libOCC/OCE or oce/*.hxx was not found on your system. No IGES/STEP support.')
        return (False, i, l)

# Return open-cascade module names depending on version
def getOCCModules(OCCIncDir=None, OCCLibDir=None):
    # default
    version = (7, 8)
    # get version from include file
    if OCCIncDir is not None:
        if os.path.exists(OCCIncDir+'/Standard_Version.hxx'):
            file = open(OCCIncDir+'/Standard_Version.hxx', 'r')
            ret = file.readlines()
            for r in ret:
                if '#define OCC_VERSION ' in r:
                    version = r.replace('#define OCC_VERSION ', '')
                    version = version.split('.')
                    version = (int(version[0]), int(version[1]))
    #print("version", version)
    allMods = []
    if version[0] <= 6:
        allMods = [
            "FWOSPlugin", "TKPLCAF", "PTKernel", "TKPrim",
            "TKAdvTools", "TKPShape", "TKBinL", "TKService",
            "TKBin", "TKShapeSchema", "TKBinTObj", "TKShHealing",
            "TKBinXCAF", "TKStdLSchema", "TKBool", "TKStdSchema",
            "TKBO", "TKSTEP209", "TKBRep", "TKSTEPAttr",
            "TKCAF", "TKSTEPBase", "TKCDF", "TKSTEP",
            "TKernel", "TKSTL", "TKFeat", "TKTObj",
            "TKFillet", "TKTopAlgo", "TKG2d", "TKV3d",
            "TKG3d", "TKVoxel", "TKGeomAlgo", "TKVRML",
            "TKGeomBase", "TKXCAFSchema", "TKHLR", "TKXCAF",
            "TKIGES", "TKXDEIGES", "TKLCAF", "TKXDESTEP",
            "TKMath", "TKXMesh", "TKMesh", "TKXmlL",
            "TKMeshVS", "TKXml", "TKNIS", "TKXmlTObj",
            "TKOffset", "TKXmlXCAF", "TKOpenGl", "TKXSBase",
            "TKPCAF"
        ]
    elif version[0] == 7:
        if version[1] <= 5:
            allMods = [
                "TKBinL", "TKBin", "TKBinTObj",
                "TKBinXCAF", "TKBool", "TKBO", "TKBRep",
                "TKCAF", "TKCDF", "TKDCAF", "TKDraw", "TKernel",
                "TKFeat", "TKFillet", "TKG2d", "TKG3d", "TKGeomAlgo",
                "TKGeomBase", "TKHLR", "TKIGES", "TKLCAF", "TKMath",
                "TKMesh", "TKMeshVS", "TKOffset", "TKOpenGl", "TKPrim",
                "TKQADraw", "TKRWMesh", "TKService", "TKShHealing", "TKStdL",
                "TKStd", "TKSTEP209", "TKSTEPAttr", "TKSTEPBase", "TKSTEP",
                "TKSTL", "TKTObjDRAW", "TKTObj", "TKTopAlgo", "TKTopTest",
                "TKV3d", "TKVCAF", "TKViewerTest", "TKVRML", "TKXCAF", "TKXDEDRAW",
                "TKXDEIGES", "TKXDESTEP", "TKXMesh", "TKXmlL", "TKXml", "TKXmlTObj",
                "TKXmlXCAF", "TKXSBase", "TKXSDRAW"
            ]
        elif version[1] == 6:
            #allMods = [
            #    "TKBin", "TKBinL", "TKBinTObj", "TKBinXCAF", "TKBO",
            #    "TKBool", "TKBRep", "TKCAF", "TKCDF", "TKernel",
            #    "TKFeat", "TKFillet", "TKG2d", "TKG3d", "TKGeomAlgo",
            #    "TKGeomBase", "TKHLR", "TKIGES", "TKLCAF", "TKMath",
            #    "TKMesh", "TKMeshVS", "TKOffset", "TKOpenGl",
            #    "TKPrim", "TKService",
            #    "TKShHealing", "TKStdLSchema",
            #    "TKStdSchema", "TKSTEP", "TKSTEP209", "TKSTEPAttr",
            #    "TKSTEPBase", "TKSTL", "TKTObj", "TKTopAlgo",
            #    "TKV3d", "TKVoxel", "TKVRML", "TKXCAF", "TKXCAFSchema",
            #    "TKXDEIGES", "TKXDESTEP", "TKXMesh", "TKXml",
            #    "TKXmlL", "TKXmlTObj", "TKXmlXCAF", "TKXSBase",
            #    "TKPCAF", "TKPLCAF", "TKNIS", "TKPShape", "TKShapeSchema"]
            allMods = [
                "TKBinL", "TKBin", "TKBinTObj", "TKBinXCAF", "TKBool",
                "TKBO", "TKBRep", "TKCAF", "TKCDF", "TKDCAF", "TKDraw",
                "TKernel", "TKFeat", "TKFillet", "TKG2d", "TKG3d",
                "TKGeomAlgo", "TKGeomBase", "TKHLR", "TKIGES",
                "TKLCAF", "TKMath", "TKMesh", "TKMeshVS", "TKOffset",
                "TKPrim", "TKQADraw", "TKRWMesh", "TKService",
                "TKShHealing", "TKStdL", "TKStd", "TKSTEP209",
                "TKSTEPAttr", "TKSTEPBase", "TKSTEP", "TKSTL",
                "TKTObj", "TKTopAlgo", "TKV3d", "TKVCAF",
                "TKVRML", "TKXCAF", "TKXDEIGES", "TKXDESTEP", "TKXMesh",
                "TKXmlL", "TKXml", "TKXmlTObj", "TKXmlXCAF", "TKXSBase"
            ]
        else:
            allMods = [
                "TKBO", "TKBRep", "TKBin", "TKBinL", "TKBinTObj",
                "TKBinXCAF", "TKBool", "TKCAF", "TKCDF",
                "TKDCAF", "TKDE", "TKDECascade", "TKDEGLTF",
                "TKDEIGES", "TKDEOBJ", "TKDEPLY", "TKDESTEP", "TKDESTL",
                "TKDEVRML", "TKDraw", "TKExpress", "TKFeat", "TKFillet",
                "TKG2d", "TKG3d", "TKGeomAlgo", "TKGeomBase",
                "TKHLR", "TKLCAF",
                "TKMath", "TKMesh", "TKMeshVS", "TKOffset",
                "TKOpenGl", "TKOpenGlTest", "TKPrim", "TKQADraw",
                "TKRWMesh", "TKService", "TKShHealing", "TKStd",
                "TKStdL", "TKTObj", "TKTObjDRAW", "TKTopAlgo",
                "TKTopTest", "TKV3d", "TKVCAF",
                "TKViewerTest", "TKXCAF", "TKXDEDRAW",
                "TKXMesh", "TKXSBase", "TKXSDRAW",
                "TKXSDRAWDE", "TKXSDRAWGLTF", "TKXSDRAWIGES",
                "TKXSDRAWOBJ", "TKXSDRAWPLY", "TKXSDRAWSTEP",
                "TKXSDRAWSTL", "TKXSDRAWVRML", "TKXml",
                "TKXmlL", "TKXmlTObj", "TKXmlXCAF", "TKernel"
            ]
    # get modules from lib
    files = os.listdir(OCCLibDir)
    allMods = []
    for f in files:
        if 'libTK' in f:
            fs = f.split('.')
            fs = fs[0]
            fs = fs.replace('lib', '')
            if 'OpenGl' in fs: continue
            if 'Vtk' in fs: continue
            allMods.append(fs)
    return allMods

#=============================================================================
# Check for png (libpng)
# additionalPaths: chemins d'installation non standards: ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkPng():
    #print("INFO: dependance to PNG STUBED.")
    #return (False, None, None)
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    l = checkLibFile__('libpng.so', additionalLibPaths)
    i = checkIncFile__('png.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: png detected at %s.'%l)
        return (True, i, l)
    elif l is None and i is not None:
        print('Info: libpng was not found on your system. No png support.')
        return (False, i, l)
    elif l is not None and i is None:
        print('Info: png.h was not found on your system. No png support.')
        return (False, i, l)
    else:
        print('Info: libpng and png.h was not found on your system. No png support.')
        return (False, i, l)

#=============================================================================
# Check for mpeg (ffmpeg)
# additionalPaths: chemins d'installation non standards: ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkMpeg():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    l = checkLibFile__('libavcodec.so', additionalLibPaths)
    i = checkIncFile__('libavcodec/avcodec.h', additionalIncludePaths)
    if i is not None:
        i = checkIncFile__('libavutil/mem.h', additionalIncludePaths)
    if i is not None:
        i = checkIncFile__('libavutil/imgutils.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: mpeg detected at %s.'%l)
        return (True, i, l)
    elif l is None and i is not None:
        print('Info: libavcodec was not found on your system. No mpeg support.')
        return (False, i, l)
    elif l is not None and i is None:
        print('Info: libavcodec/avcodec.h,  libavutil/mem.h or '
              'libavutil/imgutils.h was not found on your system. No mpeg support.')
        return (False, i, l)
    else:
        print('Info: libavcodec and libavcodec/avcodec.h,  libavutil/mem.h or '
              'libavutil/imgutils.h was not found on your system. No mpeg support.')
        return (False, i, l)

#=============================================================================
# Check for Adf
# additionalPaths: chemins d'installation non standards: ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkAdf():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    l = checkLibFile__('libcgns.so', additionalLibPaths)
    i = checkIncFile__('adf/ADF.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: Adf detected at %s.'%l)
        return (True, i, l)
    else:
        print('Info: libadf or adf/ADF.h was not found on your system. No adf support.')
        return (False, i, l)

#=============================================================================
# Check for Hdf
# additionalPaths: chemins d'installation non standards : ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie,
# liste des noms des libs)
#=============================================================================
def checkHdf():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    libnames = []
    l = checkLibFile__('libhdf5.so', additionalLibPaths)
    if l is not None: libnames.append('hdf5')
    if l is None:
        l = checkLibFile__('libhdf5_openmpi.so', additionalLibPaths)
        if l is not None: libnames.append('hdf5_openmpi')
    if l is None:
        l = checkLibFile__('libhdf5_serial.so', additionalLibPaths)
        if l is not None: libnames.append('hdf5_serial')
    i = checkIncFile__('hdf5.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: Hdf5 detected at %s.'%l)
        return (True, i, l, libnames)
    elif l is None and i is not None:
        print('Info: libhdf5 was not found on your system. No hdf5 support.')
        return (False, i, l, libnames)
    elif l is not None and i is None:
        print('Info: hdf5.h was not found on your system. No hdf5 support.')
        return (False, i, l, libnames)
    else:
        print('Info: libhdf5 and hdf5.h was not found on your system. No hdf5 support.')
        return (False, i, l, libnames)

#=============================================================================
# Check for netcdf
# additionalPaths: chemins d'installation non standards : ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie,
# liste des noms des libs)
#=============================================================================
def checkNetcdf():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    libnames = []
    l = checkLibFile__('libnetcdf.so', additionalLibPaths)
    if l is not None: libnames.append('netcdf')
    i = checkIncFile__('netcdf.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: netcdf detected at %s.'%l)
        return (True, i, l, libnames)
    elif l is None and i is not None:
        print('Info: libhnetcdf was not found on your system. No netcdf support.')
        return (False, i, l, libnames)
    elif l is not None and i is None:
        print('Info: netcdf.h was not found on your system. No netcdf support.')
        return (False, i, l, libnames)
    else:
        print('Info: libnetcdf and netcdf.h was not found on your system. No netcdf support.')
        return (False, i, l, libnames)

#=============================================================================
# Check for Mpi
# additionalPaths: chemins d'installation non standards : ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie, nom des libs)
#=============================================================================
def checkMpi():
    #print("INFO: dependance to MPI STUBED.")
    #return (False, None, None, None)
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    libnames = []
    l = checkLibFile__('libmpi.so', additionalLibPaths)
    if l is not None: libnames.append('mpi')
    if l is None:
        l = checkLibFile__('msmpi.lib', additionalLibPaths)
        if l is not None: libnames.append('msmpi')
    if l is None:
        l = checkLibFile__('libmsmpi.dll.a', additionalLibPaths)
        if l is not None: libnames.append('msmpi')

    # pour open mpi
    o = checkLibFile__('libmpi_cxx.so', additionalLibPaths)
    if o is not None and o == l: libnames.append('mpi_cxx')

    i = checkIncFile__('mpi.h', additionalIncludePaths)

    if i is not None and l is not None:
        print('Info: Mpi detected at %s.'%l)
        return (True, i, l, libnames)
    elif l is None and i is not None:
        print('Info: libmpi/msmpi was not found on your system. No Mpi support.')
        return (False, i, l, libnames)
    elif l is not None and i is None:
        print('Info: mpi.h was not found on your system. No Mpi support.')
        return (False, i, l, libnames)
    else:
        print('Info: libmpi/msmpi and mpi.h was not found on your system. No Mpi support.')
        return (False, i, l, libnames)

#=============================================================================
# Check for Mpi4py
# additionalPaths: chemins d'installation non standards : ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkMpi4py(installPath=None):
    #print("INFO: dependance to MPI STUBED.")
    #return (False, None, None, None)
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    try: import mpi4py
    except:
        print('Info: mpi4py or mpi4py.MPI.h was not found on your system. No Mpi support.')
        return (False, '', '')

    incPaths = []
    if installPath is None: installPath = getInstallPath()
    incPaths += [installPath+'/mpi4py/include']
    fileN = mpi4py.__file__
    incPaths += [os.path.dirname(fileN)+'/include']
    i = checkIncFile__('mpi4py/mpi4py.MPI.h', additionalIncludePaths+incPaths)
    if i is None:
        i = checkIncFile__('mpi4py/mpi4py.h', additionalIncludePaths+incPaths)

    if i is not None:
        print('Info: Mpi4py detected at %s.'%i)
        return (True, i, '')
    else:
        print('Info: mpi4py.MPI.h or mpi4py.h was not found on your system. No Mpi support.')
        return (False, i, '')

#=============================================================================
# Check for Cuda
# additionalPaths : chemins d'installation non standards : ['/home/toto', ...]
# Retourne : (True/False, chemin des includes, chemin de la librairie, chemin
#             executable nvcc)
#=============================================================================
def checkCuda():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    useCuda = getFromConfigDict("useCuda", False)

    # Check if the user want cuda supported
    # -------------------------------------
    if not useCuda:
        #print('Info: cuda is not activated. No cuda support.')
        return (False, None, None, None, None)
    # Check for executable
    # --------------------
    cuda_root = os.getenv("CUDA_ROOT")
    if cuda_root is None:
        print('Info: CUDA_ROOT environment variable not set. No cuda support.')
        return (False, None, None, None, None)
    has_nvcc_exe = os.access(cuda_root+"/bin/nvcc.exe", os.F_OK)
    has_nvcc     = os.access(cuda_root+"/bin/nvcc", os.F_OK)
    nvcc_exec    = None
    if not has_nvcc and not has_nvcc_exe :
        print('Info: nvcc not found at %s/bin. No cuda support.'%cuda_root)
        return (False, None, None, None, None)
    elif has_nvcc: nvcc_exec = cuda_root+"/bin/nvcc"
    else: nvcc_exec = cuda_root+"/bin/nvcc.exe"

    # Check for library :
    # ------------------
    libPaths = [cuda_root+'/lib/x64', cuda_root+'/lib/win32',
                cuda_root+'/lib64'] + additionalLibPaths
    libnames = []
    l = checkLibFile__('libcuda.so', libPaths)
    if l is None:
        l = checkLibFile__('cuda.lib', libPaths)
        if l is not None:
            libnames.append('cuda.lib')
    else:
        libnames.append('libcuda.so')
    # Check for include :
    # -------------------
    incPaths = [cuda_root+'/include',] + additionalIncludePaths
    incnames = []
    i = checkIncFile__("cuda.h", incPaths)
    if i is not None and l is not None:
        print('Info: cuda detected at %s.'%l)
        return (True, i, l, libnames, nvcc_exec)
    elif l is None and i is not None:
        print('Info: libcuda/cuda.lib was not found on your system. No cuda support.')
        return (False, i, l, libnames, nvcc_exec)
    elif l is not None and i is None:
        print('Info: cuda.h was not found on your system. No cuda support.')
        return (False, i, l, libnames, nvcc_exec)
    else:
        print('Info: libcuda/cuda.lib and cuda.h was not found on your system. No cuda support.')
        return (False, i, l, libnames, nvcc_exec)

    return (False, i, l, libnames, nvcc_exec)

#=============================================================================
# Check for paradigma python binding
# additionalPaths: chemins d'installation non standards : ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkPyParadigma():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    try: import XCore.Pypdm
    except:
        print('Info: python module for paradigma was not found on your system.')
        return (False, '', '')

    i = XCore.Pypdm.__file__
    print('Info: python module for paradigma detected at %s.'%i)
    return (True, i, '')

#=============================================================================
# Check for paradigma
# additionalPaths: chemins d'installation non standards : ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkParadigma():
    additionalIncludePaths = getAdditionalIncludePaths()
    additionalLibPaths = getAdditionalLibPaths()
    l = checkLibFile__('lipdm.so', additionalLibPaths)
    i = checkIncFile__('pdm.h', additionalIncludePaths)
    if i is not None and l is not None:
        #print('Info: Paradigma detected at %s.'%l)
        return (True, i, l)
    else:
        #print('Info: libpdm or pdm.h was not found on your system. No paradigma support.')
        return (False, i, l)

#=============================================================================
# Check for BLAS
# additionalPaths: chemins d'installation non standards: ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie,
# option de compile, nom de la librarie)
#=============================================================================
def checkBlas():
    Cppcompiler = getCompiler("Cpp")
    additionalLibPaths = getAdditionalLibPaths()
    additionalIncludePaths = getAdditionalIncludePaths()

    if Cppcompiler == 'icc' or Cppcompiler == 'icpc' or Cppcompiler == 'icx': # intel - cherche dans MKL
        libPrefix = 'libmkl_'; includePrefix = 'mkl_'; compOpt = '-mkl'
    else: # cherche std
        libPrefix = 'lib'; includePrefix = ''; compOpt = ''

    # Search for openblas than contains blas generally
    libnames = []
    libname = 'openblas'
    l = checkLibFile__(libPrefix+'openblas*.so', additionalLibPaths)
    if l is not None: libnames.append(libname)

    if l is None: # search for blas and cblas
        libname = 'blas'; foundBlas = None
        l = checkLibFile__(libPrefix+'blas*.so', additionalLibPaths)
        if l is not None: libnames.append(libname); foundBlas = l
        libname = 'cblas'; foundCBlas = None
        l = checkLibFile__(libPrefix+'cblas*.so', additionalLibPaths)
        if l is not None: libnames.append(libname); foundCBlas = l
        l = None
        if foundBlas is not None: l = foundBlas
        elif foundCBlas is not None: l = foundCBlas

    # force of mkl
    if libPrefix == 'libmkl_': libnames = ['mkl']; l = ''

    # Chemin des includes
    i = checkIncFile__(includePrefix+'cblas.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: Blas detected at %s.'%l)
        return (True, i, l, compOpt, libnames)
    elif l is None and i is not None:
        print('Info: libblas was not found on your system. No Blas support.')
        return (False, i, l, compOpt, libnames)
    elif l is not None and i is None:
        print('Info: cblas.h was not found on your system. No Blas support.')
        return (False, i, l, compOpt, libnames)
    else:
        print('Info: libblas and cblas.h was not found on your system. No Blas support.')
        return (False, i, l, compOpt, libnames)

#=============================================================================
# Check for LAPACK
# additionalPaths: chemins d'installation non standards : ['/home/toto',...]
# Retourne: (True/False, chemin des includes, chemin de la librairie,
# option de compile, nom de la librarie)
#=============================================================================
def checkLapack():
    Cppcompiler = getCompiler("Cpp")
    additionalLibPaths = getAdditionalLibPaths()
    additionalIncludePaths = getAdditionalIncludePaths()

    if Cppcompiler == 'icc' or Cppcompiler == 'icpc' or Cppcompiler == 'icx': # intel - cherche dans MKL
        libPrefix = 'libmkl_'; includePrefix = 'mkl_'; compOpt = '-mkl'
    else: # cherche std
        libPrefix = 'lib'; includePrefix = ''; compOpt = ''
    libnames = []

    # Check for openblas, it contains lapack generally
    libname = 'openblas'
    l = checkLibFile__(libPrefix+'openblas*.so', additionalLibPaths)
    if l is not None: libnames.append(libname) # no further search

    else: # Check lapack and lapacke
        libname = 'lapack'; foundLapack = None
        if l is None:
            l = checkLibFile__(libPrefix+'lapack*.so', additionalLibPaths)
        if l is not None: libnames.append(libname); foundLapack = l; l = None
        libname = 'lapacke'; foundLapacke = None
        if l is None:
            l = checkLibFile__(libPrefix+'lapacke*.so', additionalLibPaths)
        if l is not None: libnames.append(libname); foundLapacke = l

        l = None
        if foundLapack is not None: l = foundLapack
        elif foundLapacke is not None: l = foundLapacke

    i = checkIncFile__(includePrefix+'lapack.h', additionalIncludePaths)
    if i is None:
        i = checkIncFile__(includePrefix+'lapacke.h', additionalIncludePaths)
    if i is not None and l is not None:
        print('Info: Lapack detected at %s.'%l)
        return (True, i, l, compOpt, libnames)
    elif l is None and i is not None:
        print('Info: liblapack was not found on your system. No Lapack support.')
        return (False, i, l, compOpt, libnames)
    elif l is not None and i is None:
        print('Info: lapack.h or lapacke.h was not found on your system. No Lapack support.')
        return (False, i, l, compOpt, libnames)
    else:
        print('Info: liblapack and lapack.h or lapacke.h was not found on your system. No Lapack support.')
        return (False, i, l, compOpt, libnames)

#=============================================================================
# Check for Cython
# Retourne: (True/False, chemin des includes, chemin de la librairie)
#=============================================================================
def checkCython():
    try:
        import Cython.Compiler.Main as cython_compiler
        try:
            import Cython
            cythonVersion = Cython.__version__
        except: cythonVersion = True
    except: cythonVersion = False
    if cythonVersion != False:
        print('Info: found Cython version '+cythonVersion)
    return cythonVersion

def cythonize(src):
    import Cython.Compiler.Main as cython_compiler
    sys.stderr.write("cythonize: %r\n" % (src,))
    cython_compiler.compile([src], cplus=True)

#=============================================================================
# Check fortran libs
# additionalLibs: noms des libraries utilises par fortran si non conventionnels
# additionalLibPaths: chemins d'installation des libraries non standards: ['/home/toto',...]
# Retourne (True, [librairies utiles pour le fortran], [paths des librairies])
#=============================================================================
def checkFortranLibs():
    additionalLibs = getAdditionalLibs()
    additionalLibPaths = getAdditionalLibPaths()
    f77compiler = getCompiler("f77")
    useOMP = getFromConfigDict("useOMP", True)

    ret = True; libs = []; paths = []

    # librairies speciales (forcees sans check)
    libs += additionalLibs
    paths += additionalLibPaths

    # gfortran (gfortran, gomp)
    if f77compiler == 'gfortran':
        l = checkLibFile__('libgfortran.so*', additionalLibPaths)
        if l is not None:
            libs += ['gfortran']; paths += [l]

        if useOMP:
            l = checkLibFile__('libgomp.so*', additionalLibPaths)
            if l is not None:
                libs += ['gomp']; paths += [l]
            else: ret = False

    # ifort (ifcore, svml, irc, guide, iomp5)
    elif f77compiler == 'ifort':
        l = checkLibFile__('libifcore.so*', additionalLibPaths)
        if l is not None:
            libs += ['ifcore']; paths += [l]

        l = checkLibFile__('libsvml.so*', additionalLibPaths)
        if l is not None:
            libs += ['svml']; paths += [l]

        l = checkLibFile__('libirc.so*', additionalLibPaths)
        if l is not None:
            libs += ['irc']; paths += [l]

        if useOMP:
            # check guide
            l = checkLibFile__('libguide.so*', additionalLibPaths)
            if l is not None:
                libs += ['guide']; paths += [l]
            # check iomp5
            if l is None:
                l = checkLibFile__('libiomp5.so*', additionalLibPaths)
                if l is not None:
                    libs += ['iomp5']; paths += [l]
                else: ret = False

    # ifx (ifcore, svml, irc, guide, iomp5)
    elif f77compiler == 'ifx':
        l = checkLibFile__('libifcore.so*', additionalLibPaths)
        if l is not None:
            libs += ['ifcore']; paths += [l]

        l = checkLibFile__('libsvml.so*', additionalLibPaths)
        if l is not None:
            libs += ['svml']; paths += [l]

        l = checkLibFile__('libirc.so*', additionalLibPaths)
        if l is not None:
            libs += ['irc']; paths += [l]

        if useOMP:
            # check guide
            l = checkLibFile__('libguide.so*', additionalLibPaths)
            if l is not None:
                libs += ['guide']; paths += [l]
            # check iomp5
            if l is None:
                l = checkLibFile__('libiomp5.so*', additionalLibPaths)
                if l is not None:
                    libs += ['iomp5']; paths += [l]
                else: ret = False

    # pgfortran
    elif f77compiler == 'pgfortran':
        l = checkLibFile__('libnvf.so*', additionalLibPaths)
        if l is not None:
            libs += ['nvf', 'rt']; paths += [l]

        if useOMP:
            l = checkLibFile__('libnvomp.so*', additionalLibPaths)
            if l is not None:
                libs += ['nvomp']; paths += [l]
            else: ret = False

    # nvfortran
    elif f77compiler == 'nvfortran':
        l = checkLibFile__('libnvf.so*', additionalLibPaths)
        if l is not None:
            libs += ['nvf', 'rt']; paths += [l]

        if useOMP:
            l = checkLibFile__('libnvomp.so*', additionalLibPaths)
            if l is not None:
                libs += ['nvomp']; paths += [l]
            else: ret = False

    # crayftn
    elif f77compiler == 'crayftn':
        l = checkLibFile__('libf.so*', additionalLibPaths)
        if l is not None:
            libs += ['f', 'rt']; paths += [l]

        #if useOMP:
        #    l = checkLibFile__('libomp.so*', additionalLibPaths)
        #    if l is not None:
        #        libs += ['omp']; paths += [l]
        #    else: ret = False

    return (ret, libs, paths)

# Run the make command to build the wdir target
def runMakeFortran(forCompiler, opt, wdir):
    import shlex
    subprocess.run(
        ["make", "-e", f"FC={forCompiler}", f"WDIR={wdir}", *shlex.split(opt)],
        check=True
    )

#=============================================================================
# Check Cpp libs
# additionalLibs: si les libs requises ont des noms non conventionnels
# additionalLibPaths: si chemins des libraries necessaires non standards : ['/home/toto',...]
# Retourne (True, [librairies utiles a cpp], [paths des librairies])
#=============================================================================
def checkCppLibs():
    from setuptools._distutils import sysconfig
    additionalLibs = getAdditionalLibs()
    additionalLibPaths = getAdditionalLibPaths()
    Cppcompiler = getCompiler("Cpp")
    useOMP = getFromConfigDict("useOMP", True)

    ret = True; libs = []; paths = []

    # librairies additionales (forcees sans check)
    libs += additionalLibs
    paths += additionalLibPaths

    # gcc (stdc++, gomp)
    if Cppcompiler.startswith('gcc') or Cppcompiler.startswith('g++'):
        os.environ['CC'] = 'gcc'
        os.environ['CXX'] = 'g++'
        cflags = sysconfig.get_config_var('CFLAGS')
        sysconfig._config_vars['CFLAGS'] = '' # kill setup flags for CC
        sysconfig._config_vars['LDFLAGS'] = '' # kill setup flags for LD

        l = checkLibFile__('libstdc++.so*', additionalLibPaths)
        if l is not None:
            libs += ['stdc++']; paths += [l]

        if DEBUG():
            l = checkLibFile__('libasan.so*', additionalLibPaths)
            if l is not None: libs += ["asan"]
            #l = checkLibFile__('libtsan.so*', additionalLibPaths)
            #if l is not None: libs += ["tsan"]

        if useOMP:
            l = checkLibFile__('libgomp.so*', additionalLibPaths)
            if l is not None:
                libs += ['gomp']; paths += [l]
            else: ret = False

    # clang (c++, stdc++, omp)
    if Cppcompiler.startswith('clang') or Cppcompiler.startswith('clang++'):
        os.environ['CC'] = 'clang'
        os.environ['CXX'] = 'clang++'
        sysconfig._config_vars['CFLAGS'] = '' # kill setup flags for CC
        sysconfig._config_vars['LDFLAGS'] = '' # kill setup flags for LD

        if getSystem()[0] == 'Darwin':
            # On Darwin with -stdlib=libc++, do NOT link libstdc++ (GCC) to avoid
            # conflicts with libc++ (used by homebrew packages like opencascade)
            pass
        else:
            l = checkLibFile__('libstdc++.so*', additionalLibPaths)
            if l is not None:
                libs += ['stdc++']; paths += [l]
        l = checkLibFile__('libc++.so*', additionalLibPaths)
        if l is None:
            l = checkLibFile__('libc++.1.dylib', additionalLibPaths)
        if l is not None:
            libs += ['c++']; paths += [l]

        if DEBUG():
            l = checkLibFile__('libasan.so*', additionalLibPaths)
            if l is not None: libs += ["asan"]
            #l = checkLibFile__('libtsan.so*', additionalLibPaths)
            #if l is not None: libs += ["tsan"]

        if useOMP:
            l = checkLibFile__('libomp.so*', additionalLibPaths)
            if l is not None:
                libs += ['omp']; paths += [l]
            else: ret = False

    # icc (stdc++, guide ou iomp5)
    if Cppcompiler.startswith('icc') or Cppcompiler.startswith('icpc'):
        os.environ['CC'] = 'icc' # forced to overide setup.cfg
        os.environ['CXX'] = 'icpc'
        cflags = sysconfig.get_config_var('CFLAGS')
        sysconfig._config_vars['CFLAGS'] = '' # kill setup flags for CC
        sysconfig._config_vars['LDFLAGS'] = '' # kill setup flags for LD
        l = checkLibFile__('libstdc++.so*', additionalLibPaths)
        if l is not None:
            libs += ['stdc++']; paths += [l]

        l = checkLibFile__('libirc.so*', additionalLibPaths)
        if l is not None:
            libs += ['irc']; paths += [l]

        if useOMP:
            l = checkLibFile__('libguide.so*', additionalLibPaths)
            if l is not None:
                libs += ['guide']; paths += [l]
            if l is None:
                l = checkLibFile__('libiomp5.so*', additionalLibPaths)
                if l is not None:
                    libs += ['iomp5']; paths += [l]
                else: ret = False

    # icx
    if Cppcompiler == 'icx' or Cppcompiler == 'icpx':
        os.environ['CC'] = 'icx' # forced to overide setup.cfg
        os.environ['CXX'] = 'icpx'
        os.environ['LDSHARED'] = 'ifx'
        cflags = sysconfig.get_config_var('CFLAGS')
        sysconfig._config_vars['CFLAGS'] = '' # kill setup flags for CC
        sysconfig._config_vars['LDFLAGS'] = '' # kill setup flags for LD
        l = checkLibFile__('libstdc++.so*', additionalLibPaths)
        if l is not None:
            libs += ['stdc++']; paths += [l]

        if useOMP:
            l = checkLibFile__('libguide.so*', additionalLibPaths)
            if l is not None:
                libs += ['guide']; paths += [l]
            if l is None:
                l = checkLibFile__('libiomp5.so*', additionalLibPaths)
                if l is not None:
                    libs += ['iomp5']; paths += [l]
                else: ret = False

    # pgcc
    if Cppcompiler == 'pgcc' or Cppcompiler == 'pgc++':
        os.environ['CC'] = 'pgc++' # forced to overide setup.cfg
        os.environ['CXX'] = 'pgc++'
        os.environ['LDSHARED'] = 'pgfortran'
        cflags = sysconfig.get_config_var('CFLAGS')
        sysconfig._config_vars['CFLAGS'] = '' # kill setup flags for CC
        sysconfig._config_vars['LDFLAGS'] = '' # kill setup flags for LD

        l = checkLibFile__('libnvc.so*', additionalLibPaths)
        if l is not None:
            libs += ['nvc']; paths += [l]

        if useOMP:
            l = checkLibFile__('libnvomp.so*', additionalLibPaths)
            if l is not None:
                libs += ['nvomp']; paths += [l]
            else: ret = False

    # nvc
    if Cppcompiler == 'nvc' or Cppcompiler == 'nvc++':
        os.environ['CC'] = 'nvc++' # forced to overide setup.cfg
        os.environ['CXX'] = 'nvc++'
        os.environ['LDSHARED'] = 'nvfortran'
        cflags = sysconfig.get_config_var('CFLAGS')
        sysconfig._config_vars['CFLAGS'] = '' # kill setup flags for CC
        sysconfig._config_vars['LDFLAGS'] = '' # kill setup flags for LD

        l = checkLibFile__('libnvc.so*', additionalLibPaths)
        if l is not None:
            libs += ['nvc']; paths += [l]

        if useOMP:
            l = checkLibFile__('libnvomp.so*', additionalLibPaths)
            if l is not None:
                libs += ['nvomp']; paths += [l]
            else: ret = False

    # craycc
    if Cppcompiler == 'craycc' or Cppcompiler == 'craycxx':
        os.environ['CC'] = 'craycc' # forced to overide setup.cfg
        os.environ['CXX'] = 'craycxx'
        os.environ['LDSHARED'] = 'crayftn'
        cflags = sysconfig.get_config_var('CFLAGS')
        sysconfig._config_vars['CFLAGS'] = '' # kill setup flags for CC
        sysconfig._config_vars['LDFLAGS'] = '' # kill setup flags for LD

        #l = checkLibFile__('libcraymp.so*', additionalLibPaths)
        #if l is not None:
        #    libs += ['craymp']; paths += [l]
        l = checkLibFile__('libsci_cray.so*', additionalLibPaths)
        if l is not None:
            libs += ['sci_cray']; paths += [l]
        #if useOMP:
        #    l = checkLibFile__('libomp.so*', additionalLibPaths)
        #    if l is not None:
        #        libs += ['omp']; paths += [l]
        #    else: ret = False
        # craycc

    if Cppcompiler == 'cc':
        os.environ['CC'] = 'cc' # forced to overide setup.cfg
        os.environ['CXX'] = 'cc'
        os.environ['LDSHARED'] = 'ftn'
        cflags = sysconfig.get_config_var('CFLAGS')
        sysconfig._config_vars['CFLAGS'] = '' # kill setup flags for CC
        sysconfig._config_vars['LDFLAGS'] = '' # kill setup flags for LD
        l = checkLibFile__('libsci_cray.so*', additionalLibPaths)
        if l is not None:
            libs += ['sci_cray']; paths += [l]

    return (ret, libs, paths)

#==============================================================================
# Check if file exists LD_LIBRARY_PATH dirs and specified lib dirs
# file file ends with .so, also tries .a and .dylib for mac
# additionalPaths est en premier pour pouvoir forcer une librairie par config.
#==============================================================================
def checkLibFile__(file, additionalLibPaths):
    p = []
    for i in additionalLibPaths: p.append(i)
    mySystem = getSystem()
    env = os.environ

    # get paths to check
    if mySystem[0] == 'Windows':
        p1 = env.get('PATH', None)
        if p1 is not None: p += p1.split(';')
    elif mySystem[0] == 'mingw':
        p1 = env.get('PATH', None)
        if p1 is not None: p += p1.split(';')
        p1 = env.get('LD_LIBRARY_PATH', None)
        if p1 is not None: p += p1.split(';')
    else: # unix
        p1 = env.get('LD_LIBRARY_PATH', None)
        if p1 is not None: p += p1.split(':')
        p1 = env.get('PATH', None)
        if p1 is not None: p += p1.split(':')

    # add cmake paths
    p1 = env.get('CMAKE_PREFIX_PATH', None)
    if p1 is not None: p += [path+'/lib' for path in p1.split(':')]
    #p += ['/usr/local/lib', '/opt/lib', '/usr/lib', '/opt/local/lib']

    # check file in lib64, then lib
    for i in p:
        a = glob.glob(i+'64/'+file)
        if a != []: return i+'64'
        a = glob.glob(i+'/'+file)
        if a != []: return i

    # check also .a
    if '.so' in file:
        file2 = file.replace('.so', '.a')
        for i in p:
            a = glob.glob(i+'64/'+file2)
            if a != []: return i+'64'
            a = glob.glob(i+'/'+file2)
            if a != []: return i

    # for darwin, check also dylib
    if mySystem[0] == 'Darwin' and '.so' in file:
        file2 = file.replace('.so', '.dylib')
        for i in p:
            a = glob.glob(i+'64/'+file2)
            if a != []: return i+'64'
            a = glob.glob(i+'/'+file2)
            if a != []: return i

    # for msys, check also .dll.a
    if mySystem[0] == 'mingw' and '.so' in file:
        file2 = file.replace('.so', '.dll.a')
        for i in p:
            a = glob.glob(i+'64/'+file2)
            if a != []: return i+'64'
            a = glob.glob(i+'/'+file2)
            if a != []: return i

    return None

#==============================================================================
# Check if file exists in path dirs and specified include dirs
#==============================================================================
def checkIncFile__(file, additionalIncludePaths):
    p = []
    for i in additionalIncludePaths: p.append(i)
    mySystem = getSystem()
    env = os.environ
    pp = []
    if mySystem[0] == 'Windows':
        p1 = env.get('PATH', None)
        if p1 is not None: pp += p1.split(';')
        sep = '\\'
    elif mySystem[0] == 'mingw':
        p1 = env.get('PATH', None)
        if p1 is not None: pp += p1.split(';')
        p1 = env.get('LD_LIBRARY_PATH', None)
        if p1 is not None: pp += p1.split(';')
        sep = '\\'
    else: # unix
        p1 = env.get('LD_LIBRARY_PATH', None)
        if p1 is not None: pp += p1.split(':')
        p1 = env.get('PATH', None)
        if p1 is not None: pp += p1.split(':')
        sep = '/'
    #p += ['/usr/local/include', '/opt/include', '/usr/include', '/opt/local/include']
    p1 = env.get('CMAKE_PREFIX_PATH', None)
    if p1 is not None: pp += [path+'/lib' for path in p1.split(':')]
    for i, v in enumerate(pp):
        s = v.split(sep); ls = len(s)
        if ls > 0 and s[-1] == 'lib': s[-1] = 'include'
        if ls > 1 and s[-2] == 'lib': s[-2] = 'include'; s[-1] = ''
        if ls > 0 and s[-1] == 'lib64': s[-1] = 'include'
        if ls > 1 and s[-2] == 'lib64': s[-2] = 'include'; s[-1] = ''
        out = ''
        for j in s: out += j+'/'
        pp[i] = out[:-1]
    p += pp
    for i in p:
        pf = i+'/'+file
        a = os.access(pf, os.F_OK)
        if a: return i
    return None

#==============================================================================
# Ecrit les infos de build dans le fichier buildInfo.json
#==============================================================================
def writeBuildInfo(moduleFilePath=None):
    import time
    d = {}
    # Date
    execTime = time.strftime('%d/%m/%y %Hh%M', time.localtime())
    d['date'] = execTime
    # Check python
    pythonVersion, pythonIncDir, pythonLibDir, pythonLibs = checkPython()
    d['python'] = pythonVersion if pythonVersion != False else "None"
    # Check numpy
    numpyVersion, numpyIncDir, numpyLibDir = checkNumpy()
    d['numpy'] = numpyVersion if numpyVersion != False else "None"
    # Check ffmpeg
    mpeg, mpegIncDir, mpegLib = checkMpeg()
    d['mpeg'] = mpegLib if mpeg else "None"
    # Check hdf5
    hdf, hdfIncDir, hdfLib, hdflibnames = checkHdf()
    d['hdf'] = hdfLib if hdf else "None"
    # Check netcdf
    netcdf, netcdfIncDir, netcdfLib, netcdflibnames = checkNetcdf()
    d['netcdf'] = netcdfLib if netcdf else "None"
    # Check mpi
    mpi, mpiIncDir, mpiLib, mpiLibs = checkMpi()
    d['mpi'] = mpiLib if mpi else "None"
    # Check cuda
    cuda, cudaIndDir, cudaLib, cudalibNames, cudaexec = checkCuda()
    d['cuda'] = cudaLib if cuda else "None"
    # Write dictionnary
    if moduleFilePath is None: moduleFilePath = __file__
    distDir = os.path.dirname(os.path.abspath(moduleFilePath))
    filename = os.path.join(distDir, "buildInfo.json")
    includePath = os.path.dirname(distDir)
    gitOrigin = getGitOrigin(includePath)
    gitBranch = getGitBranch(includePath)
    gitHash = getGitHash(includePath)[:7]
    try:
        with open(filename, "w", encoding="utf-8") as f:
            json.dump(
                {
                    "buildDict": d,
                    "includePath": includePath,
                    "gitOrigin": gitOrigin,
                    "gitBranch": gitBranch,
                    "gitHash": gitHash
                },
                f,
                indent=4
            )
    except OSError as e:
        raise OSError(f"Cannot write file {filename}; check permissions.") from e

#==============================================================================
# Ecrit la base d'installation dans le fichier installBaseUser.json
# IN: config: dict d'install
#==============================================================================
def writeInstallBase(config):
    configKeys = [
        "description",
        "f77compiler",
        "f90compiler",
        "Cppcompiler",
        "CppAdditionalOptions",
        "f77AdditionalOptions",
        "useOMP",
        "useStatic",
        "additionalIncludePaths",
        "additionalLibs",
        "additionalLibPaths",
        "useCuda",
        "NvccAdditionalOptions"
    ]

    installDict = {
        machine: dict(zip(configKeys, cfgList))
        for machine, cfgList in config.items()
    }
    distDir = os.path.dirname(__file__)
    filename = os.path.join(distDir, "installBaseUser.json")
    try:
        with open(filename, "w", encoding="utf-8") as f:
            json.dump(installDict, f, indent=4)
    except OSError as e:
        raise OSError(f"Cannot write file {filename}; check permissions.") from e

#==============================================================================
# Sur certains unix, le chemin d'installation contient un lib64
# Cree le symlink pour que lib et lib64 soit equivalent
#==============================================================================
def symLinks(prefix):
    system, bits = getSystem()[:2]
    if bits == '64':
        installPath = os.path.join(prefix, getInstallPathSuffix())
        libPath1 = os.path.dirname(os.path.dirname(installPath))
        spls = libPath1.rsplit('/',1)
        if spls[1] == 'lib': libPath2 = spls[0]+'/lib64'
        elif spls[1] == 'lib64': libPath2 = spls[0]+'/lib'
        else: return
        ex1 = os.path.exists(libPath1)
        ex2 = os.path.exists(libPath2)
        lex1 = os.path.lexists(libPath1)
        lex2 = os.path.lexists(libPath2)
        if not ex1 and lex1: # broken link 1
            os.remove(libPath1); ex1 = False
        if not ex2 and lex2: # broken link 2
            os.remove(libPath2); ex2 = False
        if ex1 and not ex2:
            try: # may fail under windows disk system
                os.symlink(libPath1, libPath2)
            except: pass
        elif not ex1 and ex2:
            try: # may fail under windows disk system
                os.symlink(libPath2, libPath1)
            except: pass
        elif not (ex1 or ex2):
            os.makedirs(libPath1, exist_ok=True)
            try: # may fail under windows disk system
                os.symlink(libPath1, libPath2)
            except: pass

#==============================================================================
# Create a C/Api Module extension: Module.module (from module.cpp)
# IN: name: module name (eg, 'Converter')
#==============================================================================
def asList__(value):
    if value is None: return []
    return [value] if isinstance(value, str) else list(value)

def createExtension(name, sources=None, includeDirs=None, libraryDirs=None,
                    libraries=None, extraCompileArgs=None, extraLinkArgs=None,
                    **kwargs):
    from setuptools import Extension
    if "." in name: module, minor = name.split(".", 1)
    else: module = name; minor = name.lower()
    sources = asList__(sources)
    if not sources:
        m = minor.replace(".", "/")
        sources = [f"{module}/{m}.cpp"]

    includeDirs = [module] + getAdditionalIncludePaths() + asList__(includeDirs)
    libraryDirs = getAdditionalLibPaths() + asList__(libraryDirs)
    libraries = getAdditionalLibs() + asList__(libraries)
    extraCompileArgs = getCppArgs() + asList__(extraCompileArgs)
    extraLinkArgs = getLinkArgs() + asList__(extraLinkArgs)

    # C/Api module
    extensionList = [
        Extension(
            name=name,
            sources=sources,
            include_dirs=includeDirs,
            library_dirs=libraryDirs,
            libraries=libraries,
            extra_compile_args=extraCompileArgs,
            extra_link_args=extraLinkArgs,
            **kwargs
        )
    ]
    return extensionList

#==============================================================================
# Return a filtered copy of the environment variables to SCons
#==============================================================================
def getEnvForScons():
    filteredKeys = [
        "PATH", "LD_LIBRARY_PATH", "LM_LICENSE_FILE", "INTEL_LICENSE_FILE",
        "TMP", "TEMP"
    ]
    filteredKeys += [key for key in os.environ if key.startswith("SPACK")]
    return {key: os.getenv(key, "") for key in filteredKeys}

#==============================================================================
# Create an SCons environment
#==============================================================================
def createSConsEnvironment(module,
                           f77compiler=None, f90compiler=None, f95compiler=None,
                           includeDirs=None, libraryDirs=None, libraries=None):
    from SCons.Script import Environment
    if getSystem()[0] == 'mingw': tools = ['mingw']
    else: tools = None
    # Get compilers from Distutils
    cc, cxx, _, _, _, _, so_ext = getDistUtilsCompilers()
    includeDirs = asList__(module) + getAdditionalIncludePaths() + asList__(includeDirs)
    libraryDirs = getAdditionalLibPaths() + asList__(libraryDirs)
    libraries = asList__(libraries) + getAdditionalLibs()
    envDict = {
        "tools": tools,
        "CC": cc,
        "CXX": cxx,
        "AR": getAR(),
        "CPPPATH": includeDirs,
        "LIBPATH": libraryDirs,
        "LIBS": libraries,
        "SHLIBSUFFIX": so_ext,
        "SHLIBPREFIX": "",
        "LINKFLAGS": getLinkArgs(),
        "ENV": getEnvForScons(),
        "CFLAGS": getCArgs(),
        "CPPFLAGS": [],
        "CXXFLAGS": getCppArgs()
    }
    if f77compiler is not None: envDict["FORTRAN"] = f77compiler
    if f90compiler is not None: envDict["F90"] = f90compiler
    if f95compiler is not None: envDict["F95"] = f95compiler
    env = Environment(**envDict)
    env.SConsignFile(f"build/{os.getenv('ELSAPROD')}/.sconsign.dblite")
    return env

#==============================================================================
# Fortran builder
#==============================================================================
# Ajoute le fortran builder a env
# IN: dirs: include paths
def createFortranBuilder(env, dirs=[], additionalPPArgs='', additionalFortranArgs=[]):
    from SCons.Builder import Builder
    # Pre-processing
    path = ''
    for i in dirs: path += '"%s" -I'%i
    if path != '': path = path[:-3]
    PP = getPP()
    if additionalPPArgs != '': PP = PP[0:-2]+' '+additionalPPArgs+' -I'
    bld = Builder(action=PP+'%s $SOURCES $TARGETS'%path, suffix='.f',
                  src_suffix='.for')
    env.Append(BUILDERS={'FPROC': bld})
    # Fortran compiler
    fortran_builder = Builder(action='$FORTRANCOM',
                              suffix='.o', src_suffix='.f')
    env.Append(BUILDERS={'Fortran': fortran_builder})
    env.Replace(FORTRANCOM='$FORTRAN $FORTRANFLAGS -c -o $TARGET $SOURCE')
    env.Replace(FORTRANSUFFIXES=['.f', '.F', '.f90', '.F90'])
    #env.Replace(FORTRANFLAGS=getForArgs())
    #env.Replace(F90FLAGS=getForArgs())
    #env.Replace(F95FLAGS=getForArgs())
    #env.Replace(SHF90=f90compiler)
    #env.Replace(SHF95=f90compiler)
    pref = getFortranModDirPrefix()
    env.Replace(FORTRANMODDIRPREFIX=pref) # doesnt work
    env.Replace(FORTRANMODDIR='MODS') # doesnt work
    args = getForArgs()
    args += additionalFortranArgs
    if pref != '': args += [pref, 'build/'+os.getenv("ELSAPROD")] # trick
    env.Replace(FORTRANFLAGS=args)
    return env

# Scan des fichiers (fortran par defaut) et retourne un dict de dependances de
# premier niveau
def findImmediateDeps(parentFolder, searchFolder,
                      depPattern=r'^#include\s*["\'](.+?)["\']',
                      fileExtensions=['.f', '.f90', '.for']):
    import re
    searchFolder = os.path.join(parentFolder, searchFolder)
    # Fortran dependency dict mapping a source file to a list of includes
    deps = {"parentFolder": parentFolder}
    # Regexpr to find include statements
    regInclude = re.compile(depPattern, re.IGNORECASE)
    # Find all fortran files in root directory
    for root, _, files in os.walk(searchFolder):
        for infile in files:
            fileExt = os.path.splitext(infile)[1]
            if fileExt.lower() not in fileExtensions: continue
            filePath = os.path.join(root, infile)
            filePathRel = filePath.replace(parentFolder, "")
            if not filePathRel[0].isalpha(): filePathRel = filePathRel[1:]
            deps[filePathRel] = []
            # Search for include statements and add dependence to dict
            with open(filePath, 'r') as f:
                for line in f:
                    incFound = regInclude.search(line)
                    if incFound is not None:
                        includeFile = incFound.group(1)
                        includePath = os.path.join(parentFolder, includeFile)
                        if os.path.exists(includePath):
                            deps[filePathRel].append(includePath)
    return deps

# Find all dependencies (include) of a file recursively
def findAllDeps(filename, deps={}, cache=None):
    if cache is None: cache = {}
    # Use memoization for dependencies that have already been established
    if filename in cache: return cache[filename]
    includes = deps.get(filename, [])
    # Store all dependencies in a set for unicity
    allIncludes = set()
    for inc in includes:
        allIncludes.add(inc)
        relInc = inc.replace(deps["parentFolder"], "")
        if not relInc[0].isalpha(): relInc = relInc[1:]
        nestedDeps = findAllDeps(relInc, deps, cache)
        allIncludes.update(nestedDeps)
    cache[filename] = allIncludes
    return sorted(allIncludes) # sorting is important, recompiles all otherwise

# Add dependencies to Fortran builder
def envFortranWithDeps(env, filename, deps={}):
    if filename.endswith('90'): target = filename
    else: target = env.FPROC(target=filename)
    includes = findAllDeps(filename, deps=deps)
    for inc in includes: env.Depends(target, env.File(inc))
    return env.Fortran(target=target)

# Read source files listed in JSON dict(s)
def readSourceFiles(*filenames):
    def mergeDicts__(default, override):
        result = deepcopy(default)
        for key, value in override.items():
            if isinstance(value, dict) and isinstance(result.get(key), dict):
                result[key] = mergeDicts__(result[key], value)
            else:
                result[key] = deepcopy(value)
        return result

    srcs = {}
    for filename in filenames:
        with open(filename, "r", encoding="utf-8") as f:
            srcs = mergeDicts__(srcs, json.load(f))
    return srcs

# Get source files for a language and return either
#   - a list or a list of lists (grouped=True)
#   - a dict containing lists or lists of lists (grouped=False)
# Source files are filtered using a condition. If it is not met, search *_stub
def getSourceFiles(srcsDict, language="cpp", chunkSize=None, maxChunks=None,
                   grouped=True):
    if language not in ("cpp", "f77", "f90", "pyx"):
        raise ValueError("Source files can either be 'cpp', 'f77/f90' or 'pyx.")
    if language not in srcsDict:
        return [] if grouped else {"base": []}

    def _addSrcs__(srcs, key, language, condition):
        if condition:
            if grouped:
                srcs += srcsDict[language][key]
            else:
                srcs[key] = srcsDict[language][key]
        else:
            if grouped:
                srcs += srcsDict[language].get(key + "_stub", [])
            else:
                srcs[key] = srcsDict[language].get(key + "_stub", [])
        return None
    
    conditionalKeys = [
        k.replace("_stub", "") for k in srcsDict[language].keys()
        if k not in ("base", "adolc")
    ]
    if grouped:
        srcs = srcsDict[language].get("base", [])
    else:
        srcs = {"base": srcsDict[language].get("base", [])}
    for key in list(dict.fromkeys(conditionalKeys)):
        if key == "shaders":
            if grouped:
                print("Warning: shaders directory not added to source files.")
                continue
            glSrcs = getShadersSourceFiles("OpenGL")
            mesaSrcs = getShadersSourceFiles("OSMesa")
            # if GL and OSMESA use the same SHADERS version,
            # compile the sources once in the same lib
            # otherwise, use two separated libs
            if getShadersVersion("OpenGL") == getShadersVersion("OSMesa"):
                srcs["base"] += glSrcs + mesaSrcs
            else:
                srcs["opengl"] += glSrcs
                srcs["osmesa"] += mesaSrcs
        else:
            if key == "mpi":
                condition = checkMpi()[0]
            elif key == "mpi4py":
                condition = checkMpi()[0] and checkMpi4py()[0]
            elif key == "hdf":
                condition = checkHdf()[0]
            elif key == "netcdf":
                condition = checkNetcdf()[0]
            elif key == "mpeg":
                condition = getFromConfigDict(key.upper(), False) and checkMpeg()[0]
            elif key == "opengl":
                condition = True  # checkGL()[0]
            elif key == "osmesa":
                condition = checkOSMesa()[0]
            elif key == "ptscotch":
                condition = getFromConfigDict("SCOTCH", False)
            else:
                condition = getFromConfigDict(key.upper(), False)
            _addSrcs__(srcs, key, language, condition)

    if grouped and isinstance(chunkSize, int):
        nfiles = len(srcs)
        if isinstance(maxChunks, int):
            n = chunkSize*(maxChunks - 1)
            chunks = [
                srcs[i:i+chunkSize]
                for i in range(0, min(nfiles, n), chunkSize)
            ]
            if nfiles > n: chunks.append(srcs[n:])
        else:
            chunks = [srcs[i:i+chunkSize] for i in range(0, nfiles, chunkSize)]
        srcs = chunks
    return srcs

def getShadersVersion(backend):
    if backend.upper() in ("OPENGL", "OSMESA"):
        version = getFromConfigDict(f"SHADERS_{backend.upper()}_VER")
    else:
        raise ValueError('Info: unknown graphics backend: %s.' % backend)
    mySystem = getSystem()
    if mySystem[0] == 'Darwin':
        version = 120
        print("Info: Apple environment detected. Reverting to legacy shaders "
                f"for {backend}: version {version}.")
    return version

def getShadersDir(backend):
    version = getShadersVersion(backend)
    if version == 400: return 'CPlot/Shaders'
    elif version == 150: return 'CPlot/Shaders150'
    elif version == 120: return 'CPlot/Shaders120'
    raise ValueError('Info: unknown SHADERS version: %s.' % version)

def getShadersSourceFiles(backend):
    srcs = []
    shadersDir = getShadersDir(backend)
    if getShadersVersion(backend) == 400:
        srcs += [
            os.path.join(shadersDir, 'TesselationShaderManager.cpp'),
            os.path.join(shadersDir, 'TesselationControlShader.cpp'),
            os.path.join(shadersDir, 'TesselationEvaluationShader.cpp')
        ]
    srcs += [
        os.path.join(shadersDir, 'triggerShader.cpp'),
        os.path.join(shadersDir, 'FragmentShader.cpp'),
        os.path.join(shadersDir, 'VertexShader.cpp'),
        os.path.join(shadersDir, 'GeomShader.cpp'),
        os.path.join(shadersDir, 'ShaderObject.cpp'),
        os.path.join(shadersDir, 'Shader.cpp'),
        os.path.join(shadersDir, 'ShaderManager.cpp')
    ]
    return srcs

# Cree les noms des fichiers
def createFortranFiles(env, srcs, deps={}):
    for_srcs = []
    try:
        for_srcs.extend(srcs.for_srcs[:])
    except: pass
    try:
        for_srcs.extend(srcs.f90_srcs[:])
    except: pass
    ppf = []
    for f in for_srcs:
        ofile = envFortranWithDeps(env=env, filename=f, deps=deps)
        ppf.append(ofile[0])
    return ppf

def createFortranFilesNew(env, srcsDict, deps={}):
    srcs = []
    for language in ("f77", "f90"):
        if language in srcsDict:
            srcs += getSourceFiles(srcsDict, language=language)
    ppf = []
    for f in srcs:
        ofile = envFortranWithDeps(env=env, filename=f, deps=deps)
        ppf.append(ofile[0])
    return ppf

# Decoupe une liste de fichiers object en morceaux de taille egale a chunkSize
def chunkObjectFiles(ppf, chunkSize=100):
    chunked_ppf = []
    for i in range(0, len(ppf), chunkSize):
        chunked_ppf.append(ppf[i:i+chunkSize])
    return chunked_ppf

# Scan les .f pour faire les dependences (include)
def fortranScan(node, env, path, arg=None):
    import re
    # scan file to extract all possible includes.
    contents = node.get_text_contents()
    reg = re.compile(r'include\s+(\S+)$', re.M)
    names = reg.findall(contents)
    names = [name.strip() for name in names]
    names = [name.replace('"', '') for name in names]

    # remove duplications
    names = set(names)
    # remove false dep (+in KCore?)
    names = [n for n in names if not 'omp_lib.h' in n]
    return env.File(list(names))

# Cree le scanner Fortran dans env
def createFortranScanner(env):
    import SCons
    fortranscanner = SCons.Scanner.Scanner(function=fortranScan, skeys=['.for'],
                                           recursive=True)
    env.Append(SCANNERS=fortranscanner)
    return env

# Cree le scanner Cuda dans env
def createCudaScanner(env):
    import SCons
    CudaScanner = SCons.Scanner.C.CScanner()
    SCons.Tool.SourceFileScanner.add_scanner(['.cu'], CudaScanner)
    return env

# Add underlying common "NVIDIA CUDA compiler" variables that
# are used by multiple builders.
def addCommonNvccVariables(env):
    # "NVCC common command line"
    if not env.has_key('_NVCCCOMCOM'):
        # nvcc needs '-I' prepended before each include path, regardless of platform
        env['_NVCCWRAPCPPPATH'] = '${_concat("-I", CPPPATH, "", __env__)}'
        # prepend -Xcompiler before each flag
        # assemble the common command line
        env['_NVCCCOMCOM'] = '$_NVCCWRAPCPPPATH'
    return env

# Cree le builder cuda dans env
def createCudaBuilders(env, dirs=[]):
    import SCons
    # create a builder that makes PTX files from .cu files
    (ok, incCuda, libCude, libNameCuda, binCuda) = checkCuda()
    opts = getCppArgs()
    addCommonNvccVariables(env)
    path = ''
    for i in dirs: path += '-I"%s" '%i
    action_cuda = binCuda + ' -ptx '
    #for o in opts :
    #    action_cuda += o + " "
    action_cuda += path + '$NVCCFLAGS $_NVCCCOMCOM $SOURCES -o $TARGET'
    ptx_builder = SCons.Builder.Builder(action=action_cuda,
                                        emitter={},
                                        suffix='.ptx',
                                        src_suffix=['.cu'])
    env['BUILDERS']['PTXFile'] = ptx_builder

    # create builders that make static & shared objects from .cu files
    static_obj, shared_obj = SCons.Tool.createObjBuilders(env)

    NVCCCOM   = '"' + binCuda + '"' + ' -o $TARGET -c '
    SHNVCCCOM = '"' + binCuda + '"' + ' -shared -o $TARGET -c '
    #for o in opts :
    #    NVCCCOM   += o + " "
    #    SHNVCCCOM += o + " "

    NVCCCOM   += '$NVCCFLAGS $_NVCCWRAPCFLAGS $NVCCWRAPCCFLAGS $_NVCCCOMCOM $SOURCES'
    SHNVCCCOM += '$NVCCFLAGS $_NVCCWRAPSHCFLAGS $_NVCCWRAPSHCCFLAGS $_NVCCCOMCOM $SOURCES'
    # Add this suffix to the list of things buildable by Object
    static_obj.add_action('.cu', NVCCCOM)
    shared_obj.add_action('.cu', SHNVCCCOM)
    static_obj.add_emitter('.cu', SCons.Defaults.StaticObjectEmitter)
    shared_obj.add_emitter('.cu', SCons.Defaults.SharedObjectEmitter)

    return env

#==============================================================================
# Builder Cython
#==============================================================================
def cythonSuffixEmitter(env, source):
    return "$CYTHONCFILESUFFIX"

# Cree le builder Cython dans env
def createCythonBuilder(env):
    import SCons
    from SCons.Builder import Builder
    from SCons.Action import Action
    incs = " -a --cplus "
    for i in env['CPPPATH']: incs += ' -I"%s" '%i

    cypath = ''
    if "CYTHONCOMPATH" in env and env["CYTHONCOMPATH"] != "":
        SYSPATH = ""
        if "PYTHONPATH" in env: SYSPATH=env['PYTHONPATH']
        cypath = env["CYTHONCOMPATH"]
        if cypath != "": cypath += "/"
        #pypath = "PYTHONPATH=%s:%s:%s "%(RESOURCELIBPATH,CYTHONLIBPATH,SYSPATH)
        #cypath = pypath+cypath
    env["CYTHONCOM"] = cypath+"cython"+incs+" -o $TARGET $SOURCE"
    env["CYTHONCFILESUFFIX"] = ".cpp"

    c_file, cxx_file = SCons.Tool.createCFileBuilders(env)
    c_file.suffix['.pyx'] = cythonSuffixEmitter
    c_file.add_action('.pyx', Action("$CYTHONCOM"))

    cython = Builder(
        action=Action("$CYTHONCOM"),
        emitter={},
        suffix='.cpp', src_suffix='.pyx',
        single_source=1)
    env.Append(BUILDERS={'GenerateCython': cython})
    #env = createCythonScanner(env)
    return env

# Scan les .pyx pour faire les dependences (.pxd, .pxi)
def cythonScan(node, env, path, arg=None):
    import itertools
    import re
    # scan file to extract all possible cimports.
    contents = node.get_text_contents()
    names = [reo.findall(contents) for reo in [
        re.compile(r'^\s*from\s+(.+?)\s+cimport\s.*$', re.M),
        re.compile(r'^\s*cimport\s+(.+?)$', re.M),
    ]]
    names = itertools.chain(*names)
    # keep characters before " as ".
    names = [name.split(' as ')[0] for name in names]
    # split each cimport.
    names = itertools.chain(*[name.split(',') for name in names])
    names = [name.strip() for name in names]
    # remove duplications
    names = set(names)
    # prepend with the directory of the original pyx file.
    prefix = os.path.dirname(env.GetBuildPath(node))
    names = [os.path.join(prefix, '%s.pxd'%name) for name in names]
    # only take local pxd file and ignore anything unfound.
    names = [name for name in names if os.path.exists(name)]
    return [env.File(name) for name in names]

# Cree le scanner Cython dans env
def createCythonScanner(env):
    import SCons
    pyxscanner = SCons.Scanner.Scanner(function=cythonScan, skeys=['.pyx'], name='PYX')
    env.Append(SCANNERS=pyxscanner)
    return env

# Cree les targets des fichiers CPP
def createCythonFiles(env, srcs):
    cythonCpp = env.GenerateCython(srcs.pyx_srcs)
    deps = []
    for i in cythonCpp:
        base = os.path.dirname(str(i))
        deps += env.Install('../../'+base, i)
    return deps

def createCythonFilesNew(env, srcsDict):
    srcs = getSourceFiles(srcsDict, language="pyx")
    cythonCpp = env.GenerateCython(srcs)
    deps = []
    for i in cythonCpp:
        base = os.path.dirname(str(i))
        deps += env.Install('../../'+base, i)
    return deps

#==============================================================================
# Create static library and copy built files to installPath
#==============================================================================
def createStaticLibrary(env, ppf, parentFolder, moduleName):
    """
    Create a static library for a list of pre-processed Fortran and cpp files,
    and return the name of the static library
    """
    if isinstance(ppf[0], list):
        nchunks = len(ppf)
        elsaprod = os.getenv("ELSAPROD")
        staticLib = "lib{}.a".format(moduleName.lower())
        staticLibPath = os.path.join("build", elsaprod, staticLib)
        chunkedStaticLib = "lib{}{:d}.a"
        mergeL = "create {}\n".format(staticLibPath)
        for c in range(nchunks):
            mergeL += "addlib build/{}/lib{}{:d}.a\n".format(
                elsaprod, moduleName, c+1)
        mergeL += "save\nend"
        filename = os.path.join(parentFolder, 'merge.l')
        with open(filename, 'w') as f:
            f.write(mergeL)
            f.close()
        env.Command(
            staticLib,
            [chunkedStaticLib.format(moduleName, c+1) for c in range(nchunks)] + ['merge.l'],
            "ar -M < merge.l"
        )
        for c in range(nchunks):
            env.StaticLibrary(chunkedStaticLib.format(moduleName, c+1), ppf[c])
    else:
        staticLib = env.StaticLibrary(ppf)
    return staticLib

def copyBuiltFiles(env, staticLib, moduleName, installPath):
    # Copy built files and python files to the install folder
    modDir = os.path.join(installPath, moduleName)
    dp1 = env.Install(modDir, staticLib)
    dp2 = env.Install(modDir, glob.glob('{}/*.py'.format(moduleName)))
    env.Alias(target="install", source=[dp1, dp2])

def copyModuleLibrary(modname):
    """
    Copie de libmodname pour etre accessible par les autres modules
    Si libmodname.a existe, on la recopie
    Sinon, on cherche modname.so ou modname.pyd, on le recopie en libmodname.so ou dll
    """
    prod = os.getenv("ELSAPROD")
    system = getSystem()[0]
    if system == 'Windows':
        __EXTMODULE__ = '.pyd'
        __EXTSHARED__ = '.dll'
    else:
        __EXTMODULE__ = '.so'
        __EXTSHARED__ = '.so'

    modname = modname.lower()
    libPath = getLibPath()
    installPathLocal = os.path.join('build', prod)
    staticLibPath = os.path.join(installPathLocal, f"lib{modname}.a")
    dynLibPath = os.path.join(installPathLocal, modname + __EXTMODULE__)

    if os.access(staticLibPath, os.F_OK):
        # Copy static library
        shutil.copyfile(staticLibPath, os.path.join(libPath, f"lib{modname}.a"))
    else:
        if os.access(dynLibPath, os.F_OK):
            # Copy dynamic library
            shutil.copyfile(
                dynLibPath,
                os.path.join(libPath, f"lib{modname}{__EXTSHARED__}")
            )
        else:
            print(f"Error: {modname}{__EXTMODULE__} not found.")


#==============================================================================
if __name__ == "__main__":
    checkAll()
