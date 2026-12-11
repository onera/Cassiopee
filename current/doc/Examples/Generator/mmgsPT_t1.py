# - mmgs (pyTree) -
import Geom.PyTree as D
import Generator.PyTree as G
import Converter.PyTree as C
import KCore.test as test

a = D.sphere6( (0,0,0), 1., N=20, ntype='TRI' )

# Optimization
b = G.mmgs(a, optim=1)
test.testT(b, 1)

# Isotropic remeshing hmin/hmax/hausd
b = G.mmgs(a, hausd=0.01, hmax=0.1)
test.testT(b, 2)

# Isotropic refinement sizemap
a = C.initVars(a, '{sizemap}=0.2*abs({CoordinateX})+0.05')
b = G.mmgs(a)
test.testT(b, 3)
