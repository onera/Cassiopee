# - zipper -
import Post as P
import Converter as C
import Transform as T
#
# extraction of blade + hub + conge blocks only
#
a = C.convertFile2Arrays("conge_complet.plt", "bin_tp")
arrays = [a[2], a[12],a[14],a[15]]
C.convertArrays2File(arrays, "out.plt", "bin_tp")

# Sets cellN = 1 on the boundary (normal points since we removed
# the covered domain)
b = arrays[3]
s = T.subzone(b, (1,1,1), (b[2],1,b[4]))
s = C.initVars(s, 'cellN', 1)
b = T.patch(s, b, (1,1,1))
arrays[3] = b

# zipping
array = P.zipper(arrays, [])
C.convertArrays2File([array], "out2.plt","bin_tp")
