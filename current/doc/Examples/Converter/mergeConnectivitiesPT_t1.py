# - mergeConnectivities (pyTree) -
import Converter.PyTree as C
import Generator.PyTree as G
import Geom.PyTree as D
import KCore.test as test

# hexa grids
a = G.cartHexa( (0,0,0), (1,1,1), (10,10,10) )
b = G.cartHexa( (9,0,0), (1,1,1), (10,10,10) )
C._mergeConnectivities([a,b])
test.testT(a, 1)

# hexa grids separated
a = G.cartHexa( (0,0,0), (1,1,1), (10,10,10) )
b = G.cartHexa( (10,0,0), (1,1,1), (10,10,10) )
C._mergeConnectivities([a,b])
test.testT(a, 2)

# BAR grids separated
a = D.circle((0,0,0), 1., N=10)
b = D.line((5,5,0), (10,5,0), N=5)
C._convertArray2Tetra(a)
C._convertArray2Tetra(b)
C._mergeConnectivities([a,b])
test.testT(a, 3)
