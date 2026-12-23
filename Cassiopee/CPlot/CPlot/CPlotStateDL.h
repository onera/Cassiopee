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

//=============================================================================
// Keep information on the transcient software state for VBO/VAO resources
//=============================================================================
#ifndef _CPLOT_STATEDL_H_
# define _CPLOT_STATEDL_H_
# include <vector>
# include "CPlotState.h"
# include "Def/DefTypes.h"
# ifdef __SHADERS__
#  include "GL/glew.h"
# else
#  if defined(__APPLE__)
#   include <OpenGL/gl.h>
#  else
#   include <GL/gl.h>
#  endif
# endif

struct VBOHandle
{
  unsigned int vao;
  unsigned int vbo;
  unsigned int vboAttr;
};

struct CPlotStateDL : public CPlotState
{
  // VBO/VAO resources waiting for deletion on the render thread
  std::vector<VBOHandle> freeVBOList;

  virtual void freeGPUResources() {
    for (std::vector<VBOHandle>::iterator itr = freeVBOList.begin(); itr != freeVBOList.end(); itr++)
    {
      if (itr->vbo != 0) glDeleteBuffers(1, &itr->vbo);
      if (itr->vboAttr != 0) glDeleteBuffers(1, &itr->vboAttr);
      if (itr->vao != 0) glDeleteVertexArrays(1, &itr->vao);
    }
    freeVBOList.clear();
    freeGPURes = 0; // nothing to clean any more
  }
};

#endif
