# - initVars (pyTree) -
import Converter.PyTree as C
import Generator.PyTree as G

a = G.cart((0,0,0), (1,1,1), (10,10,10))
# Init to constant values
a = C.initVars(a, 'F1', 0.)
a = C.initVars(a, 'centers:G1', 1.)
# Init with string formulas
a = C.initVars(a, '{F2} = {CoordinateX}+{CoordinateY}')
a = C.initVars(a, '{centers:G2} = {centers:CoordinateX}')
# Init with a vectorized function
def G(x1, x2): return 3.*x1+2.*x2
a = C.initVars(a, 'centers:G3', G, ['centers:CoordinateX','centers:CoordinateY'], isVectorized=True)
C.convertPyTree2File(a, 'out.cgns')
