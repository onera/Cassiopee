# - deltaIndex (array) -
import numpy
import Compressor

# List of reference indexes
indRef = numpy.array([1,2,3,4,5], dtype='int32')

# List of indexes to compare with the reference
index = numpy.array([1,2,3,4], dtype='int32')

delta = Compressor.deltaIndex(index, indRef)
print(delta)
