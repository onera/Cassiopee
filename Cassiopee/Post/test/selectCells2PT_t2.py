# - selectCells (pyTree) -
# Test with a tag at centers
import Converter.PyTree as C
import Generator.PyTree as G
import Post.PyTree as P
import KCore.test as test

def F(x, y, z): return x+2*y+z

def F2(x):
    return (x > 15.)

# test on a zone + tag at centers
a = G.cart((0,0,0),(1,1,1),(11,11,11))
a = C.addBC2Zone(a, 'wall1', 'BCWall', 'imin')
a = C.addBC2Zone(a, 'overlap1', 'BCOverlap', 'jmin')
a = C.addBC2Zone(a, 'match1', 'BCMatch', 'imax', a, 'imin', [1,2,3])
a = C.initVars(a, 'Density', F, ['CoordinateX','CoordinateY','CoordinateZ'], isVectorized=True)
a = C.node2Center(a, 'Density')
a = C.initVars(a, 'centers:tag', F2, ['centers:Density'], isVectorized=True)
b = P.selectCells2(a, 'centers:tag')
t = C.newPyTree(['Base']); t[2][1][2] += [b]
test.testT(t, 1)

# test on a base
t = C.newPyTree(['Base']); t[2][1][2] += [a]
t[2][1] = C.addState(t[2][1], 'Mach', 0.6)
b = P.selectCells2(t[2][1], 'centers:tag')
test.testT(b,2)

# test on a tree
t = P.selectCells2(t, 'centers:tag')
test.testT(t,3)
