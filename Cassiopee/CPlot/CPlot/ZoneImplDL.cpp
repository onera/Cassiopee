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
#if defined (_WIN32) ||defined(_WIN64)
#  include <windows.h>
#endif

# include "CPlotStateDL.h"
# include "ZoneImplDL.h"

ZoneImplDL::ZoneImplDL() : ZoneImpl(),
			   _VBOisoField(-1), _VBOisoField2(-1), _VBOisoField3(-1)
{}
// ========================================================================
void ZoneImplDL::freeGPURes(CPlotState* pt_state, bool freeIso)
{
  CPlotStateDL& state = *static_cast<CPlotStateDL*>(pt_state);
  if (_VBOmesh.valid())
  {
    VBOHandle h = {_VBOmesh.vao, _VBOmesh.vbo, _VBOmesh.vboAttr};
    state.freeVBOList.push_back(h);
    _VBOmesh.clear();
  }
  if (_VBOsolid.valid())
  {
    VBOHandle h = {_VBOsolid.vao, _VBOsolid.vbo, _VBOsolid.vboAttr};
    state.freeVBOList.push_back(h);
    _VBOsolid.clear();
  }
  if (freeIso) 
  {
    if (_VBOiso.valid())
    {
      VBOHandle h = {_VBOiso.vao, _VBOiso.vbo, _VBOiso.vboAttr};
      state.freeVBOList.push_back(h);
      _VBOiso.clear();
    }
  }
  _GPUResUse = 1;
  state.freeGPURes = 1;
}
// ========================================================================
void
ZoneImplDL::destroyIsoField()
{
  if (_VBOiso.valid()) 
  { 
    glDeleteBuffers(1, &_VBOiso.vbo);
    if (_VBOiso.vboAttr != 0) glDeleteBuffers(1, &_VBOiso.vboAttr);
    glDeleteVertexArrays(1, &_VBOiso.vao);
    _VBOiso.clear();
    _VBOisoField = -1; 
  }
}
