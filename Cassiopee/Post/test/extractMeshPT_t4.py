# - extractMesh  on surface mesh -
import Converter.PyTree as C
import Post.PyTree as P
import Geom.PyTree as D
import KCore.test as test

# Surface function
def FS(t,u):
    x = t+u
    y = t*t+1+u*u
    z = u
    return (x,y,z)

# Create an init function
def FI(x,y,z):
    return x*x + y*y + z*z

# Creation of the surface carrying the solution
a = D.surface(FS, 50, isVectorized=True)
C._initVars(a, 'sol', FI, ['CoordinateX','CoordinateY','CoordinateZ'], isVectorized=True)

# Creation of the extraction surface
e = D.surface(FS, 100, isVectorized=True)
P._extractMesh([a], e, order=2, tol=1.e-3)
test.testT(e, 1)

# unstructured surface
a = C.convertArray2Tetra(a);
C._initVars(a, 'sol', FI, ['CoordinateX','CoordinateY','CoordinateZ'], isVectorized=True)
e = C.convertArray2Tetra(e)
P._extractMesh([a], e, order=2, tol=1.e-3)
test.testT(e, 2)

# tree
t= C.newPyTree(['Base',2]); t[2][1][2] += [a]
C._initVars(a, 'sol', FI, ['CoordinateX','CoordinateY','CoordinateZ'], isVectorized=True)
P._extractMesh(t, e, order=2, tol=1.e-3)
test.testT(e, 3)
