# - convertFile2Arrays (array) -
# Conversion of an unstructured tecplot 108 file
# to an unstructured tecplot 75 file
import Converter as C

a = C.convertFile2Arrays("Data/unstr3.plt"); print(a)
C.convertArrays2File(a, "out.plt")
