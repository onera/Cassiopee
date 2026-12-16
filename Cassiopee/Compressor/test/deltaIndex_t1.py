# - deltaIndex (array) -
import numpy
import Compressor
import Converter.Internal as Internal
import KCore.test as test

# List of reference indexes
indRef = numpy.array([1,2,3,4,5], dtype=Internal.E_NpyInt)

# List of indexes to compare with the reference
index = numpy.array([1,2,3,4], dtype=Internal.E_NpyInt)
delta = Compressor.deltaIndex(index, indRef)
test.testO(delta)
