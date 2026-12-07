# - getCurvatureTri (pyTree) -
import Converter.PyTree as C
import Generator.PyTree as G
import Geom.PyTree as D

a = D.sphere((0,0,0), 1.)
a = C.convertArray2Tetra(a)
a = G.close(a)
b = D.getCurvatureTri(a)
C.convertPyTree2File(b, 'out.cgns')
