# - convertFile2Arrays (bin_tp unstructured) -
import Converter as C

# reads an unstructured file
# puts it in an array
# and writes it back to an unstructured file
uarrays = C.convertFile2Arrays("Data/unstr.plt")

arrays = C.convertFile2Arrays("dauphin.plt")
arrays.append(uarrays[0])
C.convertArrays2File(arrays, "out.plt")
