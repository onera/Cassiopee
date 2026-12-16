# - zipper -
import Post as P
import Converter as C

# Spoiler mesh
arrays = C.convertFile2Arrays("spoiler.plt")
array = P.zipper(arrays, ['overlapTol',1.e-3])
C.convertArrays2File(array, "out.plt")
