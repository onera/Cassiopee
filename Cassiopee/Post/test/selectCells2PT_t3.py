# - selectCells2 (pyTree) -
# Test case with a tag at nodes
import Converter.PyTree  as C
import Generator.PyTree  as G
import Post.PyTree       as P
import KCore.test as test

def F(x, y, z):
    return x + 2*y + z > 20.

# test on a zone - tag at nodes - without field at center
a = G.cart((0,0,0),(1,1,1),(11,11,11))
a = C.addBC2Zone(a, 'wall1', 'BCWall', 'imin')
a = C.addBC2Zone(a, 'overlap1', 'BCOverlap', 'jmin')
a = C.addBC2Zone(a, 'match1', 'BCMatch', 'imax', a, 'imin', [1,2,3])
a = C.initVars(a, 'tag', F, ['CoordinateX','CoordinateY','CoordinateZ'], isVectorized=True)
b = P.selectCells2(a, 'tag')
test.testT(b, 1)
