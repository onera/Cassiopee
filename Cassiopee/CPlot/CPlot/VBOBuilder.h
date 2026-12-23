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
#ifndef _CPLOT_VBOBUILDER_H_
#define _CPLOT_VBOBUILDER_H_
# include <vector>
# include <cstddef>
# include "VBORes.h"
# ifdef __SHADERS__
#  include "GL/glew.h"
# else
#  if defined(__APPLE__)
#   include <OpenGL/gl.h>
#  else
#   include <GL/gl.h>
#  endif
# endif

// Record immediate-mode geometry into a CPU buffer, then upload it once
// to a VBO/VAO. Only the attributes actually used are stored.
class VBOBuilder
{
public:
  bool useNormal, useColor, useTexCoord;
  int attrStride; // in floats (normal/color/texcoord interleaved)
  int offNormal, offColor, offTexCoord; // in floats
  std::vector<double> posData; // 3 doubles per vertex (double precision)
  std::vector<float> attrData; // attrStride floats per vertex
  float curNormal[3];
  float curColor[3];
  float curTexCoord[3];
  std::vector<VBOCmd> cmds;
  bool inBegin;
  unsigned int curMode;
  int curFirst;
  int curPatchSize;

  VBOBuilder(bool n, bool c, bool t)
    : useNormal(n), useColor(c), useTexCoord(t),
      attrStride((n ? 3 : 0) + (c ? 3 : 0) + (t ? 3 : 0)),
      offNormal(0),
      offColor((n ? 3 : 0)),
      offTexCoord((n ? 3 : 0) + (c ? 3 : 0)),
      inBegin(false), curMode(0), curFirst(0), curPatchSize(0)
  {
    curNormal[0] = 0.f; curNormal[1] = 0.f; curNormal[2] = 1.f;
    curColor[0] = 1.f; curColor[1] = 1.f; curColor[2] = 1.f;
    curTexCoord[0] = 0.f; curTexCoord[1] = 0.f; curTexCoord[2] = 0.f;
  }

  int vertexCount() const { return (int)(posData.size() / 3); }

  void begin(unsigned int mode)
  {
    if (inBegin) return; // ignore nested glBegin (GL error in immediate mode)
    inBegin = true;
    curMode = mode;
    curFirst = vertexCount();
  }

  void end()
  {
    if (!inBegin) return;
    inBegin = false;
    int count = vertexCount() - curFirst;
    if (count > 0)
    {
      // Merge with the previous draw command when the mode is made of
      // independent primitives and the vertices are contiguous: this
      // reduces the number of glDrawArrays calls.
      if (!cmds.empty() && cmds.back().type == VBO_CMD_DRAW &&
          cmds.back().mode == curMode &&
          cmds.back().first + cmds.back().count == curFirst &&
          mergeable(curMode))
      {
        cmds.back().count += count;
      }
      else
      {
        VBOCmd c;
        c.type = VBO_CMD_DRAW;
        c.mode = curMode;
        c.first = curFirst;
        c.count = count;
        cmds.push_back(c);
      }
    }
  }

  // Modes whose primitives are independent: two consecutive blocks of the
  // same mode can be drawn as a single block.
  static bool mergeable(unsigned int mode)
  {
    return (mode == GL_TRIANGLES || mode == GL_QUADS || mode == GL_LINES ||
            mode == GL_POINTS || mode == GL_PATCHES);
  }

  void normal3f(float x, float y, float z)
  { curNormal[0] = x; curNormal[1] = y; curNormal[2] = z; }
  void color3f(float r, float g, float b)
  { curColor[0] = r; curColor[1] = g; curColor[2] = b; }
  void texCoord3f(float x, float y, float z)
  { curTexCoord[0] = x; curTexCoord[1] = y; curTexCoord[2] = z; }

  void vertex3d(double x, double y, double z)
  {
    posData.push_back(x);
    posData.push_back(y);
    posData.push_back(z);
    if (useNormal)
    {
      attrData.push_back(curNormal[0]);
      attrData.push_back(curNormal[1]);
      attrData.push_back(curNormal[2]);
    }
    if (useColor)
    {
      attrData.push_back(curColor[0]);
      attrData.push_back(curColor[1]);
      attrData.push_back(curColor[2]);
    }
    if (useTexCoord)
    {
      attrData.push_back(curTexCoord[0]);
      attrData.push_back(curTexCoord[1]);
      attrData.push_back(curTexCoord[2]);
    }
  }
  void vertex3f(float x, float y, float z)
  { vertex3d((double)x, (double)y, (double)z); }
  void vertex3dv(const double* v)
  { vertex3d(v[0], v[1], v[2]); }

  void lineWidth(float w)
  {
    VBOCmd c;
    c.type = VBO_CMD_LINEWIDTH;
    c.f1 = w;
    cmds.push_back(c);
  }
  void polygonOffset(float f, float u)
  {
    VBOCmd c;
    c.type = VBO_CMD_POLYGONOFFSET;
    c.f1 = f; c.f2 = u;
    cmds.push_back(c);
  }
  void patchParameteri(int size) { curPatchSize = size; }

  // Upload the recorded geometry to a VBO/VAO. Returns true if uploaded.
  // Positions are stored as double (GL_DOUBLE) to preserve precision;
  // normals/colors/texcoords are stored as float (GL_FLOAT) as in the
  // original glNormal3f/glColor3f/glTexCoord3f calls.
  bool upload(VBORes& res)
  {
    res.clear();
    if (posData.empty()) return false;

    GLuint vao = 0, vbo = 0, vboAttr = 0;
    glGenVertexArrays(1, &vao);
    glBindVertexArray(vao);

    // Position buffer (double precision)
    glGenBuffers(1, &vbo);
    glBindBuffer(GL_ARRAY_BUFFER, vbo);
    glBufferData(GL_ARRAY_BUFFER,
                 (GLsizeiptr)(posData.size() * sizeof(double)),
                 &posData[0], GL_STATIC_DRAW);
    glEnableClientState(GL_VERTEX_ARRAY);
    glVertexPointer(3, GL_DOUBLE, 0, (void*)0);

    // Attribute buffer (float precision: normal, color, texcoord)
    if (attrStride > 0)
    {
      glGenBuffers(1, &vboAttr);
      glBindBuffer(GL_ARRAY_BUFFER, vboAttr);
      glBufferData(GL_ARRAY_BUFFER,
                   (GLsizeiptr)(attrData.size() * sizeof(float)),
                   &attrData[0], GL_STATIC_DRAW);
      int s = attrStride * (int)sizeof(float);
      if (useNormal)
      {
        glEnableClientState(GL_NORMAL_ARRAY);
        glNormalPointer(GL_FLOAT, s, (void*)(size_t)(offNormal * sizeof(float)));
      }
      if (useColor)
      {
        glEnableClientState(GL_COLOR_ARRAY);
        glColorPointer(3, GL_FLOAT, s, (void*)(size_t)(offColor * sizeof(float)));
      }
      if (useTexCoord)
      {
        GLint activeTex = GL_TEXTURE0;
        glGetIntegerv(GL_ACTIVE_TEXTURE, &activeTex);
        glActiveTexture(GL_TEXTURE0);
        glEnableClientState(GL_TEXTURE_COORD_ARRAY);
        glTexCoordPointer(3, GL_FLOAT, s, (void*)(size_t)(offTexCoord * sizeof(float)));
        glActiveTexture(activeTex);
      }
    }
    glBindVertexArray(0);
    glBindBuffer(GL_ARRAY_BUFFER, 0);

    res.vao = vao;
    res.vbo = vbo;
    res.vboAttr = vboAttr;
    res.patchSize = curPatchSize;
    res.cmds.swap(cmds);
    return true;
  }
};

// Draw a recorded VBO/VAO
inline void drawVBO(const VBORes& res)
{
  if (res.vao == 0) return;
  glBindVertexArray(res.vao);
  if (res.patchSize > 0) glPatchParameteri(GL_PATCH_VERTICES, res.patchSize);
  for (size_t i = 0; i < res.cmds.size(); i++)
  {
    const VBOCmd& c = res.cmds[i];
    if (c.type == VBO_CMD_DRAW)
      glDrawArrays(c.mode, c.first, c.count);
    else if (c.type == VBO_CMD_LINEWIDTH)
      glLineWidth(c.f1);
    else if (c.type == VBO_CMD_POLYGONOFFSET)
      glPolygonOffset(c.f1, c.f2);
  }
  glBindVertexArray(0);
}

// Delete a VBO/VAO immediately
inline void deleteVBO(VBORes& res)
{
  if (res.vbo != 0) { glDeleteBuffers(1, &res.vbo); res.vbo = 0; }
  if (res.vboAttr != 0) { glDeleteBuffers(1, &res.vboAttr); res.vboAttr = 0; }
  if (res.vao != 0) { glDeleteVertexArrays(1, &res.vao); res.vao = 0; }
  res.cmds.clear();
  res.patchSize = 0;
}

#endif
