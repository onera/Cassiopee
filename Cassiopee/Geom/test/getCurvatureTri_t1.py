# - getCurvatureTri (array) -
import Converter as C
import Generator as G
import Geom as D
import Transform as T
import KCore.test as test

LOCAL = test.getLocal()

# Sphere
a = D.sphere((0,0,0), 1.)
a = C.convertArray2Tetra(a)
a = G.close(a)
b = D.getCurvatureTri(a)
#test.testA(b, 1)

# cylinder
a = D.cylinder((0,0,0), 1., 2., N=30)
a = C.convertArray2Tetra(a)
a = T.join(a)
b = D.getCurvatureTri(a)
C.convertArrays2File(b, LOCAL+'/out.plt')
