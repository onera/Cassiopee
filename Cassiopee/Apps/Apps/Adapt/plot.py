import Converter.PyTree as C
import Converter.Internal as Internal
import Generator.PyTree as G
import Transform.PyTree as T
import Post.PyTree as P
import CPlot.PyTree as CPlot

import os
import numpy
import matplotlib
import matplotlib.pyplot as plt
matplotlib.rcParams["savefig.directory"] = "."

from . import utils

PLOT_CHOICES = [
    "surface", "s",
    "integral", "i",
    "mesh", "m",
    "residuals", "r",
    "convergence", "c",
]


def plotSurfaceQuantities():
    """Plot Cp, Cf, and y+"""
    configDict = utils.loadConfig()
    runData = utils.readConfigDict(".runData.json")
    complexity = utils.getMaxComplexity(configDict=configDict)
    if complexity is None:
        return
    subcycle = utils.getMaxSubcycle(complexity, configDict=configDict)
    if subcycle is None:
        return
    fileName = utils.getFilename(
        complexity,
        subcycle,
        ftype="bndsol",
        configDict=configDict
    )
    print("point = ", runData["parameters"], flush=True)

    a = C.convertFile2PyTree(fileName)
    zones = Internal.getZones(a)
    #C.convertPyTree2File(zones, "out.cgns")

    if runData["dim"] == 3:
        CPlot.display(
            zones,
            posCam=(-1.630632655079467, 2.873435187416074, 0.6286976236973817),
            posEye=(0.0, 0.0, 0.0),
            dirCam=(0.12207915635586775, -0.1455346212885424, 0.9817924187881275),
            mode="Scalar",
            scalarField="centers:BoundaryValues.CoefPressure",
            scalarStyle=0,
            colormap=1,
            isoEdges=-0.5,
            isoScales=[
                "centers:BoundaryValues.CoefPressure",
                25,
                -0.5643301904406657,
                1.0410433261988716
            ]
        )
        CPlot.setWindowTitle(f"{complexity:d}K - {subcycle:d}", "")
    else:
        intrados = Internal.getNodeFromName(a, "wall0")
        intrados = C.center2Node(intrados, "FlowSolution#Centers")
        intrados = P.exteriorFaces(intrados)
        intrados = T.splitConnexity(intrados)
        intrados = Internal.getZones(intrados)[0]
        intrados = C.convertBAR2Struct(intrados)

        #C.convertPyTree2File(intrados, "out.cgns")
        xp1 = Internal.getNodeFromName(intrados, "CoordinateX")
        cf1 = Internal.getNodeFromName(intrados, "BoundaryValues.CoefSkinFrictionTangential")
        cp1 = Internal.getNodeFromName(intrados, "BoundaryValues.CoefPressure")
        rop1 = Internal.getNodeFromName(intrados, "BoundaryValues.Density")
        yp1 = Internal.getNodeFromName(intrados, "BoundaryValues.YPlusFirstCell")

        # Plot Cp
        # tkPlotXY.plot(
        #     [xp1, cp1],
        #     varx='CoordinateX', vary='centers:G',
        #     xlabel='x',
        #     xformat='03.1f', yformat='03.1f',
        #     legends=['courbe1', 'courbe2'],
        #     export='fig.png'
        # )
        fig1, ax1 = plt.subplots()
        ax1.plot(xp1[1], -cp1[1], marker="o", markersize=2)
        ax1.set_xlabel("x")
        ax1.set_ylabel("Cp")
        fig1.suptitle("Pressure coefficient")

        # Plot Cf
        fig2, ax2 = plt.subplots()
        ax2.plot(xp1[1], cf1[1], marker="o", markersize=2)
        ax2.set_xlabel("x")
        ax2.set_ylabel("Cf")
        fig2.suptitle("Skin friction")

        # Plot y+
        fig3, ax3 = plt.subplots()
        ax3.plot(xp1[1], yp1[1], marker="o", markersize=2)
        ax3.set_xlabel("x")
        ax3.set_ylabel("y+")
        fig3.suptitle("y+")

        plt.show()
    return None

def plotIntegralQuantities():
    """Plot convergence of lift and drag"""
    configDict = utils.loadConfig()
    runData = utils.readConfigDict(".runData.json")
    stage = "CODA"
    complexity, subcycle = utils.getComplexityList(configDict=configDict)
    print("point = ", runData["parameters"], flush=True)

    # look for files and concatenate
    out = []
    for i, c in enumerate(complexity):
        for r in range(0, subcycle[i]+1):
            fileName = utils.getFilename(c, r, "liftdrag", stage,
                                         configDict=configDict)
            if os.path.exists(fileName):
                a = C.convertFile2PyTree(fileName)
                a = Internal.getZones(a)[0]
                out.append(a)

    fp = None
    for o in out:
        fp1 = Internal.getNodeFromName(o, "CoefDrag")[1]
        if fp is None: fp = fp1
        else: fp = numpy.concatenate([fp, fp1])
    if fp is None:
        return None

    # Plot drag convergence
    fig, ax = plt.subplots()
    ni = fp.size
    xp = numpy.arange(1,ni+1)
    ax.plot(xp, fp)
    ax.set_xlabel("iterations")
    ax.set_ylabel("Drag")
    plt.show()
    return None

def plotMesh():
    """Plot mesh"""
    configDict = utils.loadConfig()
    runData = utils.readConfigDict(".runData.json")
    complexity = utils.getMaxComplexity(configDict=configDict)
    subcycle = utils.getMaxSubcycle(complexity, configDict=configDict)
    fileName = utils.getFilename(
        complexity,
        subcycle,
        ftype="volsol",
        configDict=configDict
    )
    print("point = ", runData["parameters"], flush=True)

    a = C.convertFile2PyTree(fileName)
    bbox = G.bbox(a)
    dx = bbox[3] - bbox[0]
    dy = bbox[4] - bbox[1]
    dz = bbox[5] - bbox[2]

    posCam=(bbox[0]+dx*0.5, -16., bbox[2]+dz*0.5)
    posEye=(bbox[0]+dx*0.5, 0, bbox[2]+dz*0.5)

    Internal.__FlowSolutionCenters__ = "FSC#CellAvgState"
    z = Internal.getZones(a)[0]
    if runData["dim"] == 3:
        y0 = (bbox[1]+bbox[4])*0.5
        p = P.isoSurfMC(z, "CoordinateY", y0)
        p += P.isoSurfMC(z, "CoordinateY", y0+(dy-20.)/10.)
        p += P.isoSurfMC(z, "CoordinateY", y0+2*(dy-20.)/10.)
    else:
        p = P.isoSurfMC(z, "CoordinateY", 0.5)

    CPlot.display(
        p,
        posCam=posCam,
        posEye=posEye,
        dirCam=(0.0, 0.0, 1.0),
        mode="Mesh",
        meshStyle=2,
        dim=3
    )
    CPlot.setWindowTitle(f"{complexity:d}K - {subcycle:d}", "")
    return None

def plotResiduals():
    """Plot residuals"""
    configDict = utils.loadConfig()
    runData = utils.readConfigDict(".runData.json")
    stage = "CODA"
    complexity, subcycle = utils.getComplexityList(configDict=configDict)
    print("point = ", runData["parameters"], flush=True)

    # look for files and concatenate in the right order
    out = []
    for i, c in enumerate(complexity):
        for r in range(0, subcycle[i]+1):
            fileName = utils.getFilename(c, r, "residual", stage,
                                         configDict=configDict)
            if os.path.exists(fileName):
                a = C.convertFile2PyTree(fileName)
                a = Internal.getZones(a)[0]
                out.append(a)

    #Internal.printTree(out)
    fp = None
    for o in out:
        fp1 = Internal.getNodeFromName(o, "DensityResidual")[1]
        if fp is None: fp = fp1
        else: fp = numpy.concatenate([fp, fp1])
    if fp is None:
        return None

    # Plot residuals
    fig, ax = plt.subplots()
    ni = fp.size
    xp = numpy.arange(1,ni+1)
    ax.plot(xp, fp)
    ax.set_xlabel("Iterations")
    ax.set_ylabel("Residual")
    ax.set_yscale("log")
    plt.show()
    return None

def plotConvergence():
    """Plot convergence of lift and drag"""
    configDict = utils.loadConfig()
    runData = utils.readConfigDict(".runData.json")
    stage = "CODA"
    complexity, subcycle = utils.getComplexityList(configDict=configDict)
    print("point = ", runData["parameters"], flush=True)

    # look for files and concatenate
    out = []
    for i, c in enumerate(complexity):
        for r in range(0, subcycle[i]+1):
            fileName = utils.getFilename(c, r, "liftdrag", stage,
                                         configDict=configDict)
            if os.path.exists(fileName):
                a = C.convertFile2PyTree(fileName)
                a = Internal.getZones(a)[0]
                out.append(a)

    #Internal.printTree(out)
    fp = None
    for o in out:
        fp1 = Internal.getNodeFromName(o, "CoefLift")[1]
        if fp is None: fp = fp1
        else: fp = numpy.concatenate([fp, fp1])
    if fp is None:
        return None

    # Plot lift convergence
    fig, ax = plt.subplots()
    ni = fp.size
    xp = numpy.arange(1,ni+1)
    ax.plot(xp, fp)
    ax.set_xlabel("iterations")
    ax.set_ylabel("Lift")
    plt.show()
    return None

def plot(quantities="mesh"):
    plotFunctions = {
        "surface": plotSurfaceQuantities,
        "s": plotSurfaceQuantities,
        "integral": plotIntegralQuantities,
        "i": plotIntegralQuantities,
        "mesh": plotMesh,
        "m": plotMesh,
        "residuals": plotResiduals,
        "r": plotResiduals,
        "convergence": plotConvergence,
        "c": plotConvergence,
    }
    if isinstance(quantities, str):
        quantities = quantities.split(" ")
    for quantity in quantities:
        plotFunctions[quantity]()
