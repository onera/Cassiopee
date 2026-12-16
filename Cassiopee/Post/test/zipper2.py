# - zipper -
import Post as P
import Converter as C

# Dauphin mesh
arrays = C.convertFile2Arrays("dauphin_skin.plt")
array = P.zipper(arrays, ['overlapTol',1.e-3])
C.convertArrays2File(array, "new.plt")
