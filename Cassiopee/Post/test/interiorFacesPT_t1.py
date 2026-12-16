# - interiorFaces (pyTree) -
import Converter.PyTree as C
import Post.PyTree as P
import Generator.PyTree as G
import KCore.test as test

# test interior faces in the broad sense
# faces ayant 2 voisins
a = G.cartTetra((0,0,0), (1,1.,1), (20,2,1))
C._addVars(a,'Density'); C._addVars(a,'centers:cellN')
b = P.interiorFaces(a)
test.testT(b, 1)

# test interior faces in the strict sense :
# faces having only interior nodes
a = G.cartTetra((0,0,0), (1,1.,1), (20,3,1))
C._addVars(a,'Density'); C._addVars(a,'centers:cellN')
b = P.interiorFaces(a,1)
test.testT(b, 2)

# test interior faces in the strict sense :
# faces having only interior nodes
# ici aucune
a = G.cartTetra((0,0,0), (1,1.,1), (20,2,1))
C._addVars(a,'Density'); C._addVars(a,'centers:cellN')
b = P.interiorFaces(a,1)
test.testT(b,3)
