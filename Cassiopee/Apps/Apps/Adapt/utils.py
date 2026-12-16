# utility functions
import KCore.Dist as Dist
import Converter.Mpi as Cmpi

import os
from pathlib import Path
import glob
import shutil
import json
try: import yaml
except ImportError: yaml = None
try: import tomllib
except ImportError:
    try: import tomli as tomllib
    except ImportError: tomllib = None
try: import tomli_w
except ImportError: tomli_w = None

__all__ = [
    "readConfigDict",
    "loadConfig",
    "printConfig",
    "loadIndicatorPresets",
    "loadSolverData",
    "getWorkingDir",
    "getMaxComplexity",
    "getMaxSubcycle",
    "getComplexityList",
    "getFilename",
    "cleanWorkingFolder",
    "initWorkingFolder",
]


def readConfigDict(filename):
    """Read a configuration dictionary in JSON, YAML or TOML format."""
    filename = Path(filename)
    if filename.suffix == ".yaml":
        if yaml is None:
            raise ImportError("YAML support requires pyyaml.")
        with filename.open("r", encoding="utf-8") as f:
            configDict = yaml.safe_load(f)
    elif filename.suffix == ".json":
        with filename.open("r", encoding="utf-8") as f:
            configDict = json.load(f)
    elif filename.suffix == ".toml":
        if tomllib is None:
            raise ImportError("TOML support requires tomllib.")
        with filename.open("rb") as f:
            configDict = tomllib.load(f)
    else:
        raise IOError(
            f"readConfigDict: file format of {filename} not supported."
        )
    return configDict

def asFloat__(filename, value, key, allowNone=False):
    """Cast a value to a float, optionally allowing None."""
    if value is None and allowNone:
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        raise ValueError(f"Invalid value for '{key}' in {filename}: {value!r}.")

def asBool__(filename, value, key, allowNone=False):
    """Cast a value to a boolean, optionally allowing None."""
    if value is None and allowNone:
        return None
    try:
        return bool(value)
    except (TypeError, ValueError):
        raise ValueError(f"Invalid value for '{key}' in {filename}: {value!r}.")

def asInt__(filename, value, key, allowNone=False):
    """Cast a value to an int, optionally allowing None."""
    if value is None and allowNone:
        return None
    try:
        val = int(float(value))
        if val - float(value) == 0.:
            return val
        else:
            raise TypeError(
                f"Invalid type for '{key}' in {filename}: {value!r}, "
                "must be an int."
            )
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"Invalid value for '{key}' in {filename}: {value!r}.")

def asList__(value):
    if value is None: return []
    return [value] if isinstance(value, (int, float, str)) else list(value)

def loadConfig(filename="config.yaml"):
    """Load the user config data, check its validity and fill the missing
    optional values."""
    configDict = readConfigDict(filename)
    return checkConfig(filename, configDict)

def checkConfig(filename, userConfigDict):
    """Check the validity of the user config data and fill the missing optional
    values.
    1. Load default provisions: Adapt/config/config.json.
    2. Recursively merge the user's values into the defaults.
    3. Validate and return the resulting configuration.
    """
    # Read defaults
    installPath = Dist.getInstallPath()
    defaults = os.path.join(installPath, "Apps", "Adapt",
                            "config", "config.json")
    configDict = readConfigDict(defaults)

    # HPC settings (mandatory)
    hpc = userConfigDict.get("hpc", None)
    if not isinstance(hpc, dict):
        raise TypeError(f"'hpc' must be a dictionary in {filename}.")
    if "nprocs" not in hpc:
        raise KeyError(f"'hpc.nprocs' entry missing in {filename}.")
    if "nthreads" not in hpc:
        raise KeyError(f"'hpc.nthreads' entry missing in {filename}.")
    configDict["hpc"]["nprocs"] = asInt__(
        filename,
        hpc["nprocs"],
        "hpc.nprocs"
    )
    configDict["hpc"]["nthreads"] = asInt__(
        filename,
        hpc["nthreads"],
        "hpc.nthreads"
    )

    # File settings (mandatory)
    if "files" not in userConfigDict:
        raise KeyError(f"'files' entry missing in {filename}.")
    ufiles = userConfigDict["files"]
    if not isinstance(ufiles, dict):
        raise TypeError(f"'files' must be a dictionary in {filename}.")
    for key, default in configDict["files"].items():
        if key not in ufiles:
            raise KeyError(f"'files.{key}' entry missing in {filename}.")
        if ufiles[key] is None:
            raise ValueError(f"'files.{key}' cannot be None in {filename}.")
        configDict["files"][key] = str(ufiles[key])

    # Initial mesh parameters (optional)
    umesh = userConfigDict.setdefault("initialMesh", {})
    if not isinstance(umesh, dict):
        raise TypeError(f"'initialMesh' must be a dictionary in {filename}.")
    for key, default in configDict["initialMesh"].items():
        configDict["initialMesh"][key] = asFloat__(
            filename,
            umesh.get(key, default),
            f"initialMesh.{key}",
            allowNone=True
        )
    for key in ["hmin", "hmax", "hausd"]:
        h1 = configDict["initialMesh"][key]
        h2 = configDict["initialMesh"][key+"Factor"]
        if h1 is None and h2 is None:
            print(f"Warning: Neither 'initialMesh.{key}' nor "
                  f"'initialMesh.{key}Factor' are set in {filename}. "
                  f"'initialMesh.{key}Factor' will be set to 1.0.")
            configDict["initialMesh"][key+"Factor"] = 1.0
        elif h1 is not None and h2 is not None:
            print(f"Warning: 'initialMesh.{key}' and 'initialMesh.{key}Factor' "
                  f"are both set in {filename}. 'initialMesh.{key}Factor' "
                  "will be ignored.")
            configDict["initialMesh"][key+"Factor"] = None

    # Initial background mesh parameters (optional)
    ubmesh = userConfigDict.setdefault("backMesh", {})
    if not isinstance(ubmesh, dict):
        raise TypeError(f"'backMesh' must be a dictionary in {filename}.")
    for key, default in configDict["backMesh"].items():
        configDict["backMesh"][key] = asFloat__(
            filename,
            ubmesh.get(key, default),
            f"backMesh.{key}",
            allowNone=True
        )
    h1 = configDict["backMesh"]["hausd"]
    h2 = configDict["backMesh"]["hausdFactor"]
    if h1 is None and h2 is None:
        print("Warning: Neither 'backMesh.hausd' nor "
              f"'backMesh.hausdFactor' are set in {filename}. "
              "'backMesh.hausdFactor' will be set to 0.1.")
        configDict["backMesh"]["hausdFactor"] = 0.1
    elif h1 is not None and h2 is not None:
        print("Warning: 'backMesh.hausd' and 'backMesh.hausdFactor' "
              f"are both set in {filename}. 'backMesh.hausdFactor' will "
              "be ignored.")
        configDict["backMesh"]["hausdFactor"] = None

    # Cycle settings (mandatory)
    if "cycles" not in userConfigDict:
        raise KeyError(f"'cycles' entry missing in {filename}.")
    ucycles = userConfigDict["cycles"]
    if not isinstance(ucycles, dict):
        raise TypeError(f"'cycles' must be a dictionary in {filename}.")
    for key in ("complexity", "nsubcycles", "artificialViscosity"):
        if key not in ucycles:
            raise KeyError(f"'cycles.{key}' entry missing in {filename}.")
        if not isinstance(ucycles[key], list):
            raise TypeError(f"'cycles.{key}' must be a list in {filename}.")
        configDict["cycles"][key] = [
            asInt__(filename, value, f"cycles.{key}") for value in ucycles[key]
        ]

    # Solver settings (optional)
    ncomplexities = len(configDict["cycles"]["complexity"])
    usolver = userConfigDict.setdefault("solver", {})
    if not isinstance(usolver, dict):
        raise TypeError(f"'solver' must be a dictionary in {filename}.")

    solverKeys = {
        "residualReduction": asFloat__,
        "maxIterations": asInt__
    }
    for key, castFunc in solverKeys.items():
        if key in usolver:
            configDict["solver"][key] = usolver[key]
        configDict["solver"][key] = asList__(configDict["solver"][key])
        lenkey = len(configDict["solver"][key])
        if lenkey == 1:
            configDict["solver"][key] *= ncomplexities
        elif lenkey != ncomplexities:
            raise TypeError(f"'solver.{key}' must be a list of "
                            f"length ncomplexities={ncomplexities}.")
        for i in range(ncomplexities):
            configDict["solver"][key][i] = castFunc(
                filename,
                configDict["solver"][key][i],
                f"solver.{key}[{i}]"
            )

    if "polynomialOrder" in usolver:
        configDict["solver"]["polynomialOrder"] = asInt__(
            filename,
            usolver["polynomialOrder"],
            "solver.polynomialOrder"
        )

    # Remeshing parameters (optional)
    uparams = userConfigDict.setdefault("remeshingParameters", {})
    if not isinstance(uparams, dict):
        raise TypeError(f"'remeshingParameters' must be a dictionary in {filename}.")
    boolKeys = ["l2proj"]
    intKeys = []
    for key, default in configDict["remeshingParameters"].items():
        if key in boolKeys:
            castFunc = asBool__
        elif key in intKeys:
            castFunc = asInt__
        else:
            castFunc = asFloat__
        configDict["remeshingParameters"][key] = castFunc(
            filename,
            uparams.get(key, default),
            f"remeshingParameters.{key}",
            allowNone=False
        )

    # Gas settings (optional)
    ugas = userConfigDict.setdefault("gas", {})
    if not isinstance(ugas, dict):
        raise TypeError(f"'gas' must be a dictionary in {filename}.")
    configDict["gas"]["gamma"] = asFloat__(
        filename,
        ugas.get("gamma", 1.4),
        "gas.gamma"
    )

    # Miscellaneous settings (optional)
    umisc = userConfigDict.setdefault("misc", {})
    if not isinstance(umisc, dict):
        raise TypeError(f"'misc' must be a dictionary in {filename}.")
    if "verbose" in umisc:
        configDict["misc"]["verbose"] = bool(umisc["verbose"])

    # Print full config file to disk
    outFilename, ext = os.path.splitext(filename)
    outFilename = f".{outFilename}Full{ext}"
    if ext == ".yaml":
        with Path(outFilename).open("w", encoding="utf-8") as f:
            if yaml is None:
                raise ImportError("YAML support requires pyyaml.")
            yaml.safe_dump(configDict, f, sort_keys=False, allow_unicode=True)
    elif ext == ".json":
        with Path(outFilename).open("w", encoding="utf-8") as f:
            json.dump(configDict, f, sort_keys=False, ensure_ascii=False, indent=4)
    elif ext == ".toml":
        if tomli_w is None:
            raise ImportError("TOML support requires tomli_w.")
        with Path(outFilename).open("wb") as f:
            tomli_w.dump(configDict, f)
    return configDict

def printConfig(configDict):
    """Print user config data."""
    if not Cmpi.master:
        return
    meshingParams = configDict["remeshingParameters"]
    cycleParams = configDict["cycles"]
    lenline = 88
    complexities = [str(c/1000) + 'k' for c in cycleParams['complexity']]
    print("\n" + "#"*lenline)
    print(f"# {'Mesh Adaptation prototype for CODA':^84.84} #")
    print("#"*lenline + "\n")
    print(f"{'initial mesh filename':<39}: {configDict['files']['mesh']}")
    print(f"{'output filename':<39}: {configDict['files']['outputFilename']}")
    print(f"{'complexities':<39}: {' '.join(complexities)}")
    print(f"{'max iterations per complexity':<39}: {' '.join(map(str, cycleParams['nsubcycles']))}")
    print(f"{'hmin':<39}: {meshingParams['hmin']}")
    print(f"{'hmax':<39}: {meshingParams['hmax']}")
    print(f"{'gradation parameter':<39}: {meshingParams['beta']}")
    print(f"{'curvature parameter r/h':<39}: {meshingParams['rh']}")
    print(f"{'step':<39}: {meshingParams['step']}")
    print(f"{'max angle':<39}: {meshingParams['maxAngle']}")
    print("\n" + "#"*lenline + "\n", flush=True)
    return None

def loadIndicatorPresets(filename="indicatorPresets.yaml"):
    """Load the indicator preset data and drop the reference."""
    if not os.access(filename, os.R_OK):
        installPath = Dist.getInstallPath()
        filename = os.path.join(installPath, "Apps", "Adapt",
                                "config", "indicatorPresets.json")
    indicatorData = readConfigDict(filename)
    for v in indicatorData.values():
        if "reference" in v:
            v.pop("reference")
    return indicatorData

def loadSolverData(filename="solver.yaml"):
    """Load the solver data."""
    if not os.access(filename, os.R_OK):
        installPath = Dist.getInstallPath()
        filename = os.path.join(installPath, "Apps", "Adapt",
                                "config", "solver.yaml")
    solverData = readConfigDict(filename)
    return solverData

def getWorkingDir():
    """Return the working directory."""
    # loc = os.getcwd()
    # loc = os.path.basename(loc)
    dir = "."
    return dir

def getMaxComplexity(configDict=None):
    """Return the maximum complexity as obtained from .plt files present in the
    working directory."""
    outputFolder = outputFolder = os.path.join(
        getWorkingDir(),
        configDict["files"]["outputFolder"]
    )
    outputFile = configDict["files"]["outputFilename"]
    files = glob.glob(f"{outputFolder}/{outputFile}_*K_*.plt")
    if not files:
        return None
    complexities = [
        int(os.path.basename(f).split("K_", 1)[0].rsplit("_", 1)[1])
        for f in files
    ]
    maxComp = max(complexities)
    print(f"Info: found max complexity = {maxComp}")
    return maxComp

def getMaxSubcycle(complexity, configDict=None):
    """Return the maximum subcycle for a given complexity as obtained from .plt
    files present in the working directory."""
    if configDict is None:
        configDict = loadConfig()
    outputFolder = os.path.join(
        getWorkingDir(),
        configDict["files"]["outputFolder"]
    )
    outputFile = configDict["files"]["outputFilename"]
    files = glob.glob(f"{outputFolder}/{outputFile}_{complexity}K_*.plt")
    if not files:
        return None
    subcycles = [
        int(os.path.splitext(os.path.basename(f))[0].rsplit("_", 1)[-1])
        for f in files
    ]
    maxSubcycle = max(subcycles)
    print(f"Info: found subcycle = {maxSubcycle}")
    return maxSubcycle

def getComplexityList(configDict=None):
    """Return the complexity list and maximum subcycles per complexity as
    obtained from .plt files present in the working directory."""
    if configDict is None:
        configDict = loadConfig()
    outputFolder = os.path.join(
        getWorkingDir(),
        configDict["files"]["outputFolder"]
    )
    outputFile = configDict["files"]["outputFilename"]
    files = glob.glob(f"{outputFolder}/{outputFile}_*K_*.plt")
    if not files:
        return None, None
    dc = {}
    for f in files:
        filename = os.path.basename(f)
        complexity = int(filename.split("K_", 1)[0].rsplit("_", 1)[1])
        subcycle = int(os.path.splitext(filename)[0].rsplit("_", 1)[-1])
        dc[complexity] = max(dc.get(complexity, 0), subcycle)

    complexity = sorted(dc)
    subcycle = [dc[c] for c in complexity]
    return complexity, subcycle

def getFilename(complexity, subcycle, ftype, configDict=None):
    """Return the formatted filename corresponding to a given complexity,
    subcycle, file type, and stage."""
    if configDict is None:
        configDict = loadConfig()
    outputFile = configDict["files"]["outputFilename"]
    outputFile = f"{outputFile}_{complexity}K_{subcycle}"
    suffixes = {
        "volsol": ".h5",
        "bndsol": ".plt",
        "residual": "_TimeIntegration.dat",
        "liftdrag": "_integrals_complete_wing.dat",
    }
    if ftype not in suffixes:
        raise ValueError(f"Unknown file type: {ftype}")
    filename = os.path.join(
        getWorkingDir(),
        configDict["files"]["outputFolder"],
        f"{outputFile}{suffixes[ftype]}"
    )
    return filename

def cleanWorkingFolder(configDict=None):
    """Remove simulation results from the working folder"""
    if configDict is None:
        configDict = loadConfig()
    outputFolder = os.path.join(
        getWorkingDir(),
        configDict["files"]["outputFolder"]
    )
    print("Cleaning working folder:")
    try:
        shutil.rmtree(outputFolder)
        print(f"  - {outputFolder} deleted.")
    except FileNotFoundError:
        pass
    inputFilename = os.path.splitext(configDict["files"]["mesh"])[0]
    geomFilename = os.path.splitext(configDict["files"]["geom"])[0]
    filenames = (
        ".configFull.yaml",
        ".runData.json",
        "case.step",
        "borders.cgns",
        inputFilename + "1.cgns",
        inputFilename + "2.cgns",
        inputFilename + ".cgns",
        inputFilename + ".h5",
        geomFilename + "1.cgns",
        geomFilename + "2.cgns",
        geomFilename + ".cgns",
    )
    for filename in filenames:
        try:
            os.remove(os.path.join(getWorkingDir(), filename))
            print(f"  - {filename} deleted.")
        except FileNotFoundError:
            pass
    print("Done.", flush=True)
    return None

def initWorkingFolder(templateName, folderName, force=False):
    """Copy a template into a new working folder"""
    installPath = Dist.getInstallPath()
    templatesDir = os.path.join(installPath, "Apps", "Adapt", "templates")
    wd = os.path.join(getWorkingDir(), folderName)
    try:
        os.makedirs(wd, exist_ok=force)
    except FileExistsError:
        print(f"Working directory '{wd}' already exists. Use --force to overwrite.")
        return
    except OSError as e:
        print(f"Failed to initialize working directory '{wd}': {e}.")
        return
    print(f"Copying template files into working folder '{wd}':")
    filenames = (
        "config.yaml",
        "solver.yaml",
        "plot.yaml",
        "indicatorPresets.yaml",
    )
    for filename in filenames:
        src = os.path.join(templatesDir, filename)
        dst = os.path.join(wd, filename)
        try:
            shutil.copyfile(src, dst)
            print(f"  - {filename} copied.")
        except OSError as e:
            print(f"Cannot copy {src} to {dst}: {e}.")
            pass

    templateDir = os.path.join(templatesDir, templateName)
    for filename in os.scandir(templateDir):
        if not filename.is_file(): continue
        dst = os.path.join(wd, filename.name)
        try:
            shutil.copyfile(filename.path, dst)
            print(f"  - {filename.name} copied.")
        except OSError as e:
            print(f"Cannot copy {filename.path} to {dst}: {e}.")
    print("Done.", flush=True)
    return None
