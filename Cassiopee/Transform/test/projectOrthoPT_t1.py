# - projectOrtho (pyTree) -
import Geom.PyTree as D
import Converter.PyTree as C
import Generator.PyTree as G
import Transform.PyTree as T
import KCore.test as test

# on a structured zone
a = D.sphere((0,0,0), 1., 20)
a = C.addBC2Zone(a, 'wall1', 'BCWall', 'imin')
a = C.addBC2Zone(a, 'match1', 'BCMatch', 'jmin',a, 'jmax',[1,2])
b = G.cart((-0.5,-0.5,-0.5),(0.05,0.05,0.1), (20,20,1))
C._addVars(b, 'F'); C._addVars(b, 'centers:G')
c = T.projectOrtho(b, a)
test.testT(c,1)

# on an unstructured zone
a = D.sphere((0,0,0), 1., 20)
a = C.addBC2Zone(a, 'wall1', 'BCWall', 'imin')
a = C.addBC2Zone(a, 'match1', 'BCMatch', 'jmin',a, 'jmax',[1,2])
b = G.cartTetra((-0.5,-0.5,-0.5),(0.05,0.05,0.1), (20,20,1))
C._initVars(b, 'F', 2.); C._addVars(b, 'centers:G')
c = T.projectOrtho(b, a)
test.testT(c,2)

# NS on an unstructured zone
a = D.sphere((0,0,0), 1., 20); a = C.convertArray2Tetra(a)
b = G.cartTetra((-0.5,-0.5,-0.5),(0.05,0.05,0.1), (20,20,1))
C._initVars(b, 'F',2.); C._addVars(b, 'centers:G')
c = T.projectOrtho(b, a)
t  = C.newPyTree(['Base',a,b,c])
test.testT(c,3)

# test on a tree
t = C.newPyTree(['Base',2]); t[2][1][2]+=[b]
tp = C.newPyTree(['Proj',2]); tp[2][1][2]+=[a]
t2 = T.projectOrtho(t,tp)
test.testT(t2,4)
