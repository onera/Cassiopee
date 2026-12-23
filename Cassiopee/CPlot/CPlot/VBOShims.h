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
#ifndef _CPLOT_VBOSHIMS_H_
#define _CPLOT_VBOSHIMS_H_
// Redirect immediate-mode GL calls to a local VBOBuilder named 'builder'.
#define glBegin(mode) builder.begin(mode)
#define glEnd() builder.end()
#define glVertex3d(x,y,z) builder.vertex3d(x,y,z)
#define glVertex3f(x,y,z) builder.vertex3f(x,y,z)
#define glVertex3dv(v) builder.vertex3dv(v)
#define glNormal3f(x,y,z) builder.normal3f(x,y,z)
#define glColor3f(r,g,b) builder.color3f(r,g,b)
#define glTexCoord3f(x,y,z) builder.texCoord3f(x,y,z)
#define glLineWidth(w) builder.lineWidth(w)
#define glPolygonOffset(f,u) builder.polygonOffset(f,u)
// glPatchParameteri is a GLEW macro: undef it before redirecting
#ifdef glPatchParameteri
#undef glPatchParameteri
#endif
#define glPatchParameteri(p,v) builder.patchParameteri(v)
#endif
