# - convertFile2Arrays (fmt v3d) -
# - convertArrays2File (fmt v3d) -
import Converter as C

# Reads the file in.plt into arrays
arrays = C.convertFile2Arrays("infmt.v3d", "fmt_v3d")

# Save the list in fmt_v3d format
C.convertArrays2File(arrays, "outfmt.v3d", "fmt_v3d")
