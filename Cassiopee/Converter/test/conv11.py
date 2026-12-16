# - convertFile2Arrays (binary tecplot) -
# - convertArrays2File (formatted tecplot) -
import Converter as C

# Reads the file in.plt into arrays
arrays = C.convertFile2Arrays("in.plt")

# Save the list in fmt_tp format
C.convertArrays2File(arrays, "out.tp", "fmt_tp")
