# - generateAMRMesh (pyTree) -
import Converter.PyTree as C
import Converter.Mpi as Cmpi
import Converter.Internal as Internal
import Generator.AMR as G_AMR
import Generator.PyTree as G
import Geom.PyTree as D
import Geom.IBM as D_IBM
import Post.PyTree as P
import KCore.test as test

LOCAL = test.getLocal()

# 3D test case (Sphere)
dimPb = 3
tb1 = G.cart((0.,0.,0.), (0.1,0.1,0.1), (10,20,5))
tb1 = P.exteriorFaces(tb1)
tb2 = D.sphere((0.5,3.,0), 0.5, 20)
tb = C.newPyTree(['Base', tb1, 'Base2', tb2])

# Create tbox (Simple box)
tb1 = D.box((2,1,-0.5), (3,2,0.5))
tbox = C.newPyTree(['Base3', tb1])

# Input parameters
dim = dimPb
check = False
levelMax = 0
numMinDxLarge = 1
octreeMode = 1
vmins = [10,8,6]
snears = 2e-02
vminsTbox = 3
dfars = 20

# Set IBM parameters to input tree + symmetrize pb
D_IBM._setDfar(tb,dfars)
for bNum, b in enumerate(Internal.getBases(tb)):
    D_IBM._setSnear(b, snears*(bNum+1))
D_IBM._symmetrizePb(tb, ['Base', 'Base2'], snears, 2)
D_IBM._setSnear(tbox, 8*snears)

# Step 1 - get IBM Info
tbNoSym, tbWithBox, tbWithBoxNoSym, tbExtSym, nbases, nboxes, vmins, snears, snearsTb = G_AMR.getIBMInfo(
    tb, tbox, None, vmins, vminsTbox, snears, dim=dim, levelMax=levelMax, verbose=0)
if Cmpi.master:
    test.testT(tbNoSym,1)
    test.testT(tbWithBox, 5)
    test.testT(tbWithBoxNoSym, 6)
    test.testO(snears, 7)
    test.testO(snearsTb, 8)
    test.testO(vmins, 9)

# Step 2 - generate skeleton mesh
o, dfars, vmins, snears, hmin, tCartIn = G_AMR.generateIBMCoarseMesh(
    tb, tbWithBoxNoSym, nbases, dfars, vmins, snears, snearsTb,
    dim=dim, levelMax=levelMax, octreeMode=octreeMode, numMinDxLarge=numMinDxLarge, tIn=None)
if Cmpi.master:
    test.testT(o, 10)
    test.testO(vmins, 11)
    test.testO(snears, 12)
    test.testO(dfars, 13)