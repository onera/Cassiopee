# - addLayers (pyTree) -
import Converter.PyTree as C
import Connector.PyTree as X
import Generator.PyTree as G
import Transform.PyTree as T
import Converter.Internal as Internal
import KCore.test as test

def sphere(x,y,z):
    return (x*x + y*y + z*z >= 0.48**2).astype(float)

# Structured case
# cellN field at nodes
a = G.cart((-2.,-1.,-1.), (0.1,0.1,0.1), (21,21,21))
b = T.translate(a, (2,0,0)); b[0] = 'cart2'
t = C.newPyTree(['Cart', a, b])
t = X.connectMatch(t)
t = C.fillEmptyBCWith(t, 'nref', 'BCFarfield')
t = C.initVars(t, 'Density', 1.)
t = C.initVars(t, 'cellN', sphere, ['CoordinateX', 'CoordinateY', 'CoordinateZ'], isVectorized=True)
nod = 1
for d in [-2, -1, 0, 1, 2, 5]:
    tp = Internal.copyTree(t)
    t2 = X.addLayers(tp, depth=d, dir=1, cellNName='cellN')
    test.testT(t2, nod); nod+=1

# Field at centers
a = G.cart((-2.,-1.,-1.), (0.1,0.1,0.1), (21,21,21))
b = T.translate(a, (2,0,0)); b[0] = 'cart2'
t = C.newPyTree(['Cart', a, b])
t = X.connectMatch(t)
t = C.fillEmptyBCWith(t, 'nref', 'BCFarfield')
t = C.initVars(t, 'Density', 1.)
t = C.initVars(t, 'centers:cellN', sphere, ['centers:CoordinateX', 'centers:CoordinateY', 'centers:CoordinateZ'], isVectorized=True)
for d in [-2, -1, 0, 1, 2, 5]:
    tp = Internal.copyTree(t)
    t2 = X.addLayers(tp, depth=d, dir=1, cellNName='centers:cellN')
    test.testT(t2, nod); nod += 1
