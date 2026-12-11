# - convertFile2PyTree -
# - FSDM format -
import Converter.Internal as Internal
import Converter.PyTree as C
import Generator.PyTree as G
import KCore.test as test

LOCAL = test.getLocal()

a = G.cartTetra((-0.05,0.45,0.05), (0.1,0.1,0.1), (5,5,5))
b = G.cartPyra((0.4,0.4,0.), (0.1,0.1,0.1), (5,5,5))
c = G.cartPenta((0.,0.,0.), (0.1,0.1,0.1), (5,5,5))
d = G.cartHexa((0.4,0.,0.), (0.1,0.1,0.1), (5,5,5))

z = C.mergeConnectivity([a,b,c,d], None)
t = C.newPyTree(['Base', [z]])

C._initVars(t, '{centers:Density}={centers:CoordinateX}*{centers:CoordinateY}')
C._initVars(t, '{centers:MomentumX}={centers:CoordinateX}')

# test ME + FSC
C.convertPyTree2File(t, LOCAL+'/out.h5')
t2 = C.convertFile2PyTree(LOCAL+'/out.h5')
test.testT(t2, 1)

# test NGon + FSC
t = C.convertArray2NGon(t, api=3)
C.convertPyTree2File(t, LOCAL+'/out.h5')
t2 = C.convertFile2PyTree(LOCAL+'/out.h5')
test.testT(t2, 2)