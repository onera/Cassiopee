# - extractMesh
#  unstructured extraction mesh -
import Converter as C
import Post as P
import Generator as G
import KCore.test as test

# Mesh at nodes
ni = 30; nj = 40; nk = 10
m = G.cart((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))

c = C.array('ro,rou, rov,row,roe,cellN', ni, nj, nk)
c = C.initVars(c, 'ro', 1.)
c = C.initVars(c, 'rou', 1.)
c = C.initVars(c, 'rov', 0.)
c = C.initVars(c, 'row', 0.)
c = C.initVars(c, 'roe', 1.)
c = C.initVars(c, 'cellN', 1)
m = C.addVars([m,c])

# Create an unstructured extraction mesh
a = G.cart( (0.,0.,0.), (1., 0.1, 0.1), (20, 20, 1))
a = C.convertArray2Tetra(a)

# on a list - order 2 only
a2 = P.extractMesh([m], [a])
test.testA(a2,1)

# Extracts the solution on the extraction mesh
for i in [2,3,5]:
    print('Computing order %d...'%i)
    a2 = P.extractMesh([m], a, i)
    test.testA([a2], i)
