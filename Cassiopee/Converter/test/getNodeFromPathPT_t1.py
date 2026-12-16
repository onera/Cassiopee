# - getNodeFromPath (pyTree) -
import Converter.PyTree as C
import Generator.PyTree as G
import Converter.Internal as Internal
import KCore.test as test

a = G.cart( (0,0,0), (1,1,1), (10,10,10) )
t = C.newPyTree(['Base']); t[2][1][2].append(a)

# Access to the root node (the 3 are equivalent)
root = Internal.getNodeFromPath(t, '')
root = Internal.getNodeFromPath(t, '/')
root = Internal.getNodeFromPath(t, 'CGNSTree')
test.testT(root, 3)

# Access via the root node (the 3 are equivalent)
coords = Internal.getNodeFromPath(t, 'CGNSTree/Base/cart/GridCoordinates')
coords = Internal.getNodeFromPath(t, '/Base/cart/GridCoordinates')
coords = Internal.getNodeFromPath(t, 'Base/cart/GridCoordinates')
test.testT(coords, 1)

# Relative access (the 2 are equivalent)
base = Internal.getNodeFromPath(t, 'Base')
coords = Internal.getNodeFromPath(base, 'cart')
coords = Internal.getNodeFromPath(base, '/cart')
test.testT(coords, 2)
