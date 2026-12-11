"""Module to submit a result to the DB and/or to the model"""
import Converter.PyTree as C
import Converter.Internal as Internal
import Roms.DB.DataBase as DataBase
import sys

from . import utils


def submit(state="STOP"):
    if state == "STOP":
        sys.exit(1)  # end of DOE

    # Get parameters
    configDict = utils.loadConfig()
    runData = utils.readConfigDict(".runData.json")
    point = runData["parameters"]
    point["complexity"] = 0.
    parameters = list(point.keys())

    # Open data base
    db = DataBase.DataBase("CODABASE", parameters=parameters, mode="a")

    if state == "FAIL": # computation fails in some way but point is present
        # we create a failed entry in data base and return 0 for iterative runs
        # to go on
        db.register("FAIL", point, data=None)
        sys.exit(0)

    # if state == "SUCCESS":
    # check global convergence

    # Add to DB
    utils.getWorkingDir()
    stage = 'CODA'
    complexity, subcycle = utils.getComplexityList(configDict=configDict)

    # Save all final complexities
    for c, comp in enumerate(complexity):
        ite = subcycle[c]
        point["complexity"] = comp
        fileName = utils.getFilename(comp, ite, ftype='volsol',
                                     configDict=configDict)
        # Load volume solution
        t = C.convertFile2PyTree(fileName)
        # Filter solution fields
        Internal._rmNodesFromName(t, "FSC#AvgAugState")
        Internal._rmNodesFromName(t, "FSC#BoundaryValues")
        Internal._rmNodesFromName(t, "FSC#CODAHessian")
        Internal._rmNodesFromName(t, "FSC#EDC")
        Internal._rmNodesFromName(t, "FSC#PP")
        Internal._rmNodesFromName(t, "FSC#PP2")
        Internal._rmNodesFromName(t, "FSC#ResidualBased")
        Internal._rmNodesFromName(t, "FSC#SD")
        Internal._rmNodesFromName(t, "FSC#SSED")
        Internal._rmNodesFromName(t, "FSC#SSL")
        Internal._rmNodesFromName(t, "FSC#State")
        Internal._rmNodesFromName(t, "FSC#State1")
        Internal._rmNodesFromName(t, "FSC#State2")
        Internal._rmNodesFromName(t, "FSC#State3")
        Internal._renameNode(t, "FSC#CellAvgState", "FlowSolution#Centers")
        # Load boundary solution
        fileName = utils.getFilename(comp, ite, ftype='bndsol',
                                     configDict=configDict)
        tb = C.convertFile2PyTree(fileName)
        walls = Internal.getNodesFromName(tb, 'wall*')
        #walls = C.center2Node(walls, 'FlowSolution#Centers')
        nodes = Internal.getNodesFromType(walls, 'DataArray_t')
        for n in nodes:
            n[0] = n[0].replace('BoundaryValues.', '')
        C._addBase2PyTree(t, "Bnd", cellDim=2)
        node = Internal.getNodeFromName1(t, "Bnd")
        node[2] += walls
        db.register("SUCCESS", point, data=t)


if __name__ == "__main__":
    if len(sys.argv) <= 1:
        sys.exit(1)
    submit(state=sys.argv[1])
