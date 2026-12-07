# - generateAMRMesh (pyTree) -
import Converter.PyTree as C
import Converter.Mpi as Cmpi
import Converter.Internal as Internal
import Transform.PyTree as T
import Generator.AMR as G_AMR
import Generator.PyTree as G
import Geom.PyTree as D
import Geom.IBM as D_IBM
import KCore.test as test

LOCAL = test.getLocal()

# 2D test case (two NACA0012 profiles with multiple snears)
a = D.naca(12.)
dimPb = 2
D_IBM._setIBCType(a,"Musker")
D_IBM._setDfar(a, 10.)
a = T.splitNParts(a, 2)
for i, z in enumerate(Internal.getZones(a)):
    D_IBM._setSnear(z, 0.001*(i+1))

b = Internal.copyTree(a)
T._translate(b, (0.,-1.,0.))
for i, z in enumerate(Internal.getZones(b)):
    D_IBM._setSnear(z, 0.004*(i+1))

tb = C.newPyTree(["Base1", a, "Base2", b])

# Create tbox (one square)
a1 = D.line((1.5,-0.2,0), (2.5,-0.2,0))
a2 = D.line((2.5,-0.2,0), (2.5, 0.8,0))
a3 = D.line((2.5, 0.8,0), (1.5, 0.8,0))
a4 = D.line((1.5, 0.8,0), (1.5,-0.2,0))

a = T.join([a1,a2,a3,a4])
D_IBM._setDfar(a, 10.)
D_IBM._setSnear(a, 0.004)

tbox = C.newPyTree(["tbox1", a])

# Input parameters
dim = dimPb
check = False
levelMax = 0
numMinDxLarge = 1
octreeMode = 1
vmins = [[25,24,24,20,21,5,4]]
snears = 1e-03
vminsTbox = 3
dfars = 10

# Step 1 - get IBM Info
tbNoSym, tbWithBox, tbWithBoxNoSym, tbExtSym, nbases, nboxes, vmins, snears, snearsTb = G_AMR.getIBMInfo(
    tb, tbox, None, vmins, vminsTbox, snears, dim=dim, levelMax=levelMax, verbose=0)
if Cmpi.master:
    test.testT(tbNoSym,1)
    test.testT(tbWithBox, 10)
    test.testT(tbWithBoxNoSym, 11)
    test.testO(snears, 12)
    test.testO(snearsTb, 13)
    test.testO(vmins, 14)

# Step 2 - generate skeleton mesh
o, dfars, vmins, snears, hmin, tCartIn = G_AMR.generateIBMCoarseMesh(
    tb, tbWithBoxNoSym, nbases, dfars, vmins, snears, snearsTb,
    dim=dim, levelMax=levelMax, octreeMode=octreeMode, numMinDxLarge=numMinDxLarge, tIn=None)
if Cmpi.master:
    test.testT(o, 15)
    test.testO(vmins, 16)
    test.testO(snears, 17)
    test.testO(dfars, 18)

# Step 3 - generate offsets
toffset = G_AMR.generateOffsetIBM(
    tbWithBox, nbases, nboxes, dfars, vmins, snears, dim=dim, opt=False, tbExtSym=tbExtSym, blankCellsAlgo='xray', tCartIn=tCartIn, verbose=0)
if Cmpi.master:
    test.testT(toffset, 19)
