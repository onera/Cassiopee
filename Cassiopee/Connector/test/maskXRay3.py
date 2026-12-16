# - maskXRay (array) -
# 2D TRI case
# test pierce points XRAY
# 2D surface case with body in TRI

import Converter as C
import Connector as X
import Generator as G
import Transform as T

surf = G.cylinder((0.,0.,0.), 0., 1., 360., 0., 1., (50,50,2))
surf = T.subzone(surf,(1,50,1),(50,50,2))
surf = C.convertArray2Tetra(surf)
res = [surf]
res0 =  X.maskXRay__(res, 0.,2)
C.convertArrays2File(res0, "out.plt")
