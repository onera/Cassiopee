# - reorder (pyTree) -
# test for two non connex BARS
import Generator.PyTree as G
import Transform.PyTree as T
import Converter.PyTree as C
import KCore.test as test
import Post.PyTree as P
import Geom.PyTree as D

a = D.circle((0,0,0), 1., N=10)
b = D.line((5,5,0), (10,5,0), N=5)
C._convertArray2Tetra(a)
C._convertArray2Tetra(b)
a = T.join([a,b])
T._reorder(a, (-1,))
test.testT(a, 1)
