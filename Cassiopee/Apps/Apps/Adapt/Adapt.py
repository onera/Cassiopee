"""Main module for mesh adaptation."""
import KCore.Dist as Dist
import os
import sys
import time
import subprocess
import argparse

from . import utils
from . import plot
from .submit import submit

__all__ = [
    "main"
]

# parse command line arguments
def parseArgs():
    """Parse command-line arguments"""
    installPath = Dist.getInstallPath()
    templatesDir = os.path.join(installPath, "Apps", "Adapt", "templates")
    parser = argparse.ArgumentParser(prog="kadapt", add_help=False)
    subparsers = parser.add_subparsers(dest="command")
    subparsers.add_parser(
        "clean",
        aliases=["c"],
        help="Clean working folder."
    )

    templateNames = sorted(
        entry.name for entry in os.scandir(templatesDir)
        if entry.is_dir() and not entry.name.startswith("_")
    )

    def checkInitTemplate__(name):
        if name not in templateNames:
            raise argparse.ArgumentTypeError(f"Invalid template name: {name}.")
        return name

    initParser = subparsers.add_parser(
        "init",
        aliases=["i"],
        help="Initialize the working folder from a template."
    )
    initParser.add_argument(
        "template",
        nargs="?",
        type=checkInitTemplate__,
        default="cylinder",
        metavar="{" + ",".join(templateNames) + "}",
    )
    initParser.add_argument(
        "-n",
        "--name",
        default=None,
        metavar="NAME",
        help="Name of the working directory (defaults to the template name).",
    )
    initParser.add_argument(
        "-f",
        "--force",
        action="store_true",
        help="Force initialization even if the working directory already exists.",
    )

    def checkPlotQuantity__(value):
        if value not in plot.PLOT_CHOICES:
            raise argparse.ArgumentTypeError(f"Invalid plot quantity: {value}.")
        return value

    plotParser = subparsers.add_parser(
        "plot",
        aliases=["p"],
        help="Monitor results."
    )
    plotParser.add_argument(
        "quantities",
        nargs="*",
        type=checkPlotQuantity__,
        default=["mesh"],
        metavar="{" + ",".join(plot.PLOT_CHOICES) + "}",
    )

    runParser = subparsers.add_parser(
        "run",
        aliases=["r"],
        help="Run simulation."
    )
    runParser.add_argument(
        "-s",
        "--stop-after-component",
        type=int,
        choices=(0, 1),
        metavar="{0,1}",
        help="Stop after building the specified component.",
    )

    helpParser = subparsers.add_parser(
        "help",
        aliases=["h"],
        help="Show this help message and exit."
    )
    helpParser.add_argument("topic", nargs="?")
    args = parser.parse_args()
    return args, parser, subparsers

def runStage(name, command, logFile, description):
    """Run a stage of the adaptation process: solve, remesh, or interpolate."""
    print(f"# --- {name}", flush=True)
    env = os.environ.copy()
    env["PYTHONEXE"] = sys.executable
    startTime = time.perf_counter()
    with open(logFile, "w") as log:
        result = subprocess.run(
            command,
            stdout=log,
            stderr=subprocess.STDOUT,
            cwd=os.getcwd(),
            env=env,
            check=False
        )
    endTime = time.perf_counter()
    if result.returncode != 0:
        print(f"FAILED {description} after {endTime - startTime:.3f} sec",
              flush=True)
        submit("FAIL")
    print(f"Done {description} in {endTime - startTime:.3f} sec", flush=True)
    return None

def solve(args, logfile, hpcDict):
    """Run the solver."""
    runStage(
        "SOLVER",
        [
            "kpython",
            "-n", str(hpcDict["nprocs"]),
            "-t", str(hpcDict["nthreads"]),
            "-m", "Apps.Adapt.run",
            *args
        ],
        logfile,
        "computing"
    )
    return None

def remesh(args, logfile):
    """Run the remesher."""
    runStage(
        "REMESH",
        [
            "kpython",
            "-m", "Apps.Adapt.remesh",
            *args
        ],
        logfile,
        "remeshing"
    )
    return None

def interpolate(args, logfile):
    """Interpolate field data onto the newly adapted mesh."""
    runStage(
        "INTERPOLATE",
        [
            "kpython",
            "-m", "Apps.Adapt.interp",
            *args
        ],
        logfile,
        "interpolating"
    )
    return None

# Main function lauched by kadapt
def adapt(args):
    """Main routine for mesh adaptation."""
    # Load configuration
    configDict = utils.loadConfig()
    cycleParams = configDict["cycles"]
    remeshingParameters = configDict["remeshingParameters"]
    verbose = configDict["misc"]["verbose"]

    # Print configuration
    utils.printConfig(configDict)

    # Shorthands and restart mechanism
    outputFolder = configDict["files"]["outputFolder"]
    os.makedirs(outputFolder, exist_ok=True)
    outputFile = configDict["files"]["outputFilename"]
    suffix = configDict["files"]["remesh"]
    polynomialOrder = configDict["solver"]["polynomialOrder"]
    complexities = cycleParams["complexity"]
    nsubcycles = cycleParams["nsubcycles"]
    cIni = utils.getMaxComplexity(configDict=configDict)
    if cIni is None:
        # No solution files found, clean start
        c0 = 0; sc0 = 0
    else:
        if cIni*1.e3 not in complexities:
            print(f"FAILED Restart: last computed complexity {cIni}k "
                  "not found in config.", flush=True)
            submit("FAIL")
        c0 = complexities.index(cIni*1.e3)
        sc0 = utils.getMaxSubcycle(cIni, configDict=configDict)
        if sc0 > nsubcycles[c0]-1:
            print(f"FAILED Restart: last computed subcycle, {sc0}, for "
                  f"complexity {cIni} not found in config.", flush=True)
            submit("FAIL")
        if sc0 == nsubcycles[c0]-1:
            if c0 == len(complexities)-1:
                print(f"Restart: all complexities were already computed.", flush=True)
                sys.exit(0)
            c0 += 1; sc0 = 0
        else:
            sc0 += 1

    # Setup case
    if c0 == 0 and sc0 == 0:
        env = os.environ.copy()
        result = subprocess.run(
            ["bash", "kpython", configDict["files"]["scenario"]],
            cwd=os.getcwd(),
            capture_output=True,
            text=True,
            env=env,
            check=True
        )
        if verbose:
            print(result.stdout, flush=True)
        if result.returncode != 0:
            print(result.stderr, flush=True)
            sys.exit(result.returncode)
        if args.stop_after_component == 0: sys.exit(0)

        try:
            from . import components
            components._buildComponent(configDict)
            if args.stop_after_component == 1: sys.exit(0)
        except Exception as e:
            print(configDict)
            print(f"Error: {e}.")
            print("FAILED building components.", flush=True)
            submit("FAIL")

    # Adaptation loop
    startTime = time.perf_counter()
    for i, complexity in enumerate(complexities[c0:]):
        ic = c0 + i
        prefix = f"{outputFile}_{complexity//1000}K"

        if ic == 0 and sc0 == 0:
            # First run
            artificialViscosity = 1
        else:
            artificialViscosity = cycleParams["artificialViscosity"][ic]

        for jsc in range(sc0, nsubcycles[ic]):
            print(
                f"> COMPLEXITY = {complexity//1000}k : SUBCYCLE = {jsc}",
                flush=True
            )

            if jsc == 0:
                if ic == 0:
                    # Original mesh
                    inputFilename = configDict["files"]["mesh"]
                else:
                    # Final remeshed output of previous complexity
                    inputFilename = (
                        f"{outputFile}_{complexities[ic-1]//1000}K_"
                        f"{nsubcycles[ic-1]-1}{suffix}.h5"
                    )
                    inputFilename = os.path.join(outputFolder, inputFilename)
            else:
                # Previous remeshed output of current complexity
                inputFilename = f"{prefix}_{jsc-1}{suffix}.h5"
                inputFilename = os.path.join(outputFolder, inputFilename)

            # Build argument lists
            solverLogfile = os.path.join(outputFolder, f"{prefix}_{jsc}.txt")
            solverArgs = [
                "-i", inputFilename,
                "-o", os.path.join(outputFolder, f"{prefix}_{jsc}.h5"),
                "-l", os.path.join(outputFolder, f"{prefix}_{jsc}.dat"),
                "-p", str(polynomialOrder),
                "--AV", str(artificialViscosity),
                "--complexity-index", str(ic),
                "--subcycle-index", str(jsc),
            ]
            if ic > 0 or jsc > 0:
                solverArgs.append("-r")

            remeshLogfile = os.path.join(
                outputFolder,
                f"{prefix}_{jsc}{suffix}.txt"
            )
            remeshArgs = [
                "-i", os.path.join(outputFolder, f"{prefix}_{jsc}.h5"),
                "-o", os.path.join(outputFolder, f"{prefix}_{jsc}{suffix}.h5"),
                "-n", str(complexity),
                "--complexity-index", str(ic),
                "--subcycle-index", str(jsc),
            ]
            if remeshingParameters["l2proj"]:
                remeshArgs.append("--l2proj")

            interpLogfile = os.path.join(
                outputFolder,
                f"{prefix}_{jsc}_interp.txt"
            )
            interpArgs = [
                "-i", os.path.join(outputFolder, f"{prefix}_{jsc}.h5"),
                "-t", os.path.join(outputFolder, f"{prefix}_{jsc}{suffix}.h5"),
                "-o", os.path.join(outputFolder, f"{prefix}_{jsc}{suffix}.h5"),
                "--p_in", str(polynomialOrder),
                "--p_out", str(polynomialOrder),
                "--complexity-index", str(ic),
                "--subcycle-index", str(jsc),
            ]

            # Run all 3 stages
            solve(solverArgs, solverLogfile, configDict["hpc"])
            remesh(remeshArgs, remeshLogfile)
            interpolate(interpArgs, interpLogfile)

        # Reset subcycle offset
        sc0 = 0

    endTime = time.perf_counter()
    print(f"Mesh adaptation ended in {endTime - startTime:.3f} sec", flush=True)
    submit("SUCCESS")

def main():
    def confirm__(msg):
        answer = input(f"{msg} [y/N] ").strip().lower()
        if answer not in ("yes", "y"):
            print("Aborted.")
            sys.exit(0)
    args, parser, subparsers = parseArgs()
    if args.command in ("clean", "c"):
        confirm__("Clean output files?")
        utils.cleanWorkingFolder()
    elif args.command in ("init", "i"):
        folderName = args.template if args.name is None else args.name
        confirm__(f"Initilize working folder '{folderName}' from template "
                  f"'{args.template}'?")
        utils.initWorkingFolder(args.template, folderName=folderName,
                                force=args.force)
    elif args.command in ("run", "r"):
        adapt(args)
    elif args.command in ("plot", "p"):
        plot.plot(args.quantities)
    elif args.command in ("help", "h"):
        if args.topic:
            subparsers.choices[args.topic].print_help()
        else:
            parser.print_help()
        return
    else:
        parser.print_help()
        sys.exit(1)


if __name__ == "__main__":
    main()
