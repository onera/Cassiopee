# include <cstdlib>
# include "DataDL.h"
//# include "DataVBO.h"
// ########################################################################
Data* Data::getInstance()
{
  switch(Data::_renderID) {
  case Data::DL:
  case Data::VBO:
    return DataDL::getInstance();
  default:
    exit(EXIT_FAILURE);
    return NULL;
  }
}
