# - getCurvatureTri (array) -
import Converter as C
import Generator as G
import Geom as D

a = D.sphere((0,0,0), 1.)
a = C.convertArray2Tetra(a)
a = G.close(a)
b = D.geom.getCurvatureTri(a)
C.convertArrays2File(b, 'out.plt')
