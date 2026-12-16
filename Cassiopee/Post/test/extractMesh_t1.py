# - extractMesh (array) -
import Converter as C
import Post as P
import Generator as G
import KCore.test as test

# Mesh at nodes
ni = 30; nj = 40; nk = 10
m = G.cart((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))
m = C.initVars(m, 'ro', 1.)

# Create an extraction mesh
a = G.cart((0.,0.,0.), (0.01, 0.01, 0.1), (40, 40, 1))

# on a list - order 2 only
a2 = P.extractMesh([m], [a], order=2)
test.testA(a2,1)

# Extracts the solution on the extraction mesh
for i in [2,3,5]:
    #print('Computing order %d...'%i)
    a2 = P.extractMesh([m], a, i)
    test.testA([m,a2], i)

# With a hook
hook = C.createHook([m], function='extractMesh')
for i in [2,3,5]:
    a2 = P.extractMesh([m], a, i, hook=[hook])
    test.testA([m,a2], i)
C.freeHook(hook)
