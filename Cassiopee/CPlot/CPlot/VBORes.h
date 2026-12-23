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
#ifndef _CPLOT_VBORES_H_
#define _CPLOT_VBORES_H_
# include <vector>

// Command types stored in a VBORes command list
#define VBO_CMD_DRAW 0
#define VBO_CMD_LINEWIDTH 1
#define VBO_CMD_POLYGONOFFSET 2

struct VBOCmd
{
  int type;            // VBO_CMD_*
  unsigned int mode;   // GLenum for VBO_CMD_DRAW
  int first;           // first vertex for VBO_CMD_DRAW
  int count;           // vertex count for VBO_CMD_DRAW
  float f1, f2;        // parameters for state commands
  VBOCmd() : type(0), mode(0), first(0), count(0), f1(0.f), f2(0.f) {}
};

struct VBORes
{
  unsigned int vao;    // vertex array object id
  unsigned int vbo;    // position vertex buffer object id (double)
  unsigned int vboAttr; // attribute vertex buffer object id (float)
  int patchSize;       // patch size for GL_PATCHES
  std::vector<VBOCmd> cmds; // ordered draw/state commands
  VBORes() : vao(0), vbo(0), vboAttr(0), patchSize(0) {}
  bool valid() const { return vao != 0; }
  void clear() { vao = 0; vbo = 0; vboAttr = 0; patchSize = 0; cmds.clear(); }
};

#endif
