# - convertFile2Arrays (binary png) -
import Converter as C

a = C.convertFile2Arrays('Data/test.png')
C.convertArrays2File(a, 'out.plt')
