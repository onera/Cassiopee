# - extractMesh  on surface mesh -
import Converter as C
import Post as P
import Geom as D
import KCore.test as test

# Surface function
def FS(t,u):
    x = t+u
    y = t*t+1+u*u
    z = u
    return (x,y,z)

# Creation of the initialization function
def FI(x,y,z):
    return x*x + y*y + z*z

# Creation of the surface carrying the solution
a = D.surface(FS, 50, isVectorized=True)
a = C.initVars(a, 'sol', FI, ['x','y','z'], isVectorized=True)

# Creation of the extraction surface
e = D.surface(FS, 100, isVectorized=True)
e2 = P.extractMesh([a], e, order=2, tol=1.e-3)
test.testA([a,e2], 1)
e2 = P.extractMesh([a], [e], order=2, tol=1.e-3)
test.testA(e2, 2)
