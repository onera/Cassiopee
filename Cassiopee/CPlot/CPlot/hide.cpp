/*    
    Copyright 2013-2026 ONERA.

    This file is part of Cassiopee.

    Cassiopee is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Cassiopee is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Cassiopee.  If not, see <http://www.gnu.org/licenses/>.
*/

# include "kcore.h"
# include "cplot.h"
# include "Data.h"
# include "GL/freeglut_ext.h"

// Hide
PyObject* K_CPLOT::hide(PyObject* self, PyObject* args)
{
  glutHideWindow();
  Py_INCREF(Py_None);
  return Py_None;
}

// Show
PyObject* K_CPLOT::show(PyObject* self, PyObject* args)
{
  glutShowWindow();
  Py_INCREF(Py_None);
  return Py_None;
}

// Close the display window and leave the glut main loop
PyObject* K_CPLOT::close(PyObject* self, PyObject* args)
{
#ifndef __MESA__
  Data* d = Data::getInstance();
  d->_closeRequested = 1;
  if (glutGet(GLUT_INIT_STATE) != 0)
  {
    // make glutMainLoop return instead of exiting the process
    glutSetOption(GLUT_ACTION_ON_WINDOW_CLOSE, GLUT_ACTION_GLUTMAINLOOP_RETURNS);
    glutLeaveMainLoop();
  }
#endif
  Py_INCREF(Py_None);
  return Py_None;
}
