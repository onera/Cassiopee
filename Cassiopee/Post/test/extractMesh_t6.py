# - extractMesh
# 1-  cartesian tetra interpolation mesh
# 2-   "             "         tetra+struct
# 3-  same thing but at order 3
# 4-  same thing but triangular extraction mesh

import Converter as C
import Post as P
import Generator as G
import KCore.test as test
import numpy

tol = 1.e-6

# Create a function
def F(x,y,z): return numpy.cos(x)

# Mesh at nodes
ni = 11; nj = 11; nk = 11;
m = G.cartTetra((0,0,0), (1./(ni-1),1./(nj-1),1./(nk-1)), (ni,nj,nk))

# init by function
m = C.initVars(m, 'F', F, ['x','y','z'], isVectorized=True)

# Create an extraction mesh
a = G.cart((0.,0.,0.), (0.1, 0.1, 0.1), (20, 20, 1))

# Extracts the solution on the extraction mesh
a2 = P.extractMesh([m], a, order=2, tol=tol)
test.testA([m,a2], 1)

# test structured
# Mesh at nodes
ni2 = 20; nj2 = 15; nk2 = 12
m2 = G.cart((0.5,0.1,0), (1./(ni2-1),1./(nj2-1),1./(nk2-1)), (ni2,nj2,nk2))

# init by function
m2 = C.initVars(m2, 'F', F, ['x','y','z'], isVectorized=True)

#Extracts the solution on the extraction mesh from
# structured and unstructured grids
# order 2

a3 = P.extractMesh([m,m2], a, order=2, tol=tol)
test.testA([m,m2,a3],2)

# test order 3
a4 = P.extractMesh([m,m2], a, order=3, tol=tol)
test.testA([m,m2,a4], 3)

# test unstructured extraction mesh
b = C.convertArray2Tetra(a)
a5 = P.extractMesh([m,m2], b, order=2, tol=tol)
test.testA([m,m2,a5], 4)

a6 = P.extractMesh([m,m2], [b], order=2, tol=tol)
test.testA(a6,5)
