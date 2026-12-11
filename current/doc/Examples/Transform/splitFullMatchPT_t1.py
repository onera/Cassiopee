# - splitFullMatch (pyTree) -
import Generator.PyTree as G
import Transform.PyTree as T
import Converter.PyTree as C
import Connector.PyTree as X
import KCore.test as test

# 2D STRUCT - jmax (split dir 1)
z0 = G.cart((0.,0.,0.), (1,1,1), (10,10,1))
z1 = G.cart((0.,9.,0.), (1,1,1), (5,10,1))
z2 = G.cart((4.,9.,0.), (1,1,1), (6,10,1))
t = C.newPyTree(['Base', z0, z1, z2])
t = X.connectMatch(t, dim=2)
T._splitFullMatch(t)
test.testT(t, 1)

# 2D STRUCT - jmin (split dir 1)
z0 = G.cart((0.,0.,0.), (1,1,1), (10,10,1))
z1 = G.cart((0.,-9.,0.), (1,1,1), (5,10,1))
z2 = G.cart((4.,-9.,0.), (1,1,1), (6,10,1))
t = C.newPyTree(['Base', z0, z1, z2])
t = X.connectMatch(t, dim=2)
T._splitFullMatch(t)
test.testT(t, 2)

# 2D STRUCT - imax (split dir 2)
z0 = G.cart((0.,0.,0.), (1,1,1), (10,10,1))
z1 = G.cart((9.,0.,0.), (1,1,1), (10,5,1))
z2 = G.cart((9.,4.,0.), (1,1,1), (10,6,1))
t = C.newPyTree(['Base', z0, z1, z2])
t = X.connectMatch(t, dim=2)
T._splitFullMatch(t)
test.testT(t, 3)

# 2D STRUCT - imin (split dir 2)
z0 = G.cart((0.,0.,0.), (1,1,1), (10,10,1))
z1 = G.cart((-9.,0.,0.), (1,1,1), (10,5,1))
z2 = G.cart((-9.,4.,0.), (1,1,1), (10,6,1))
t = C.newPyTree(['Base', z0, z1, z2])
t = X.connectMatch(t, dim=2)
T._splitFullMatch(t)
test.testT(t, 4)
