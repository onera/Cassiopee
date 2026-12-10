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

#include "occ.h"
#include "TopoDS.hxx"
#include "TopoDS_Shape.hxx"
#include "TopTools_IndexedMapOfShape.hxx"
#include "TopExp.hxx"
#include "TopExp_Explorer.hxx"
#include "BRepPrimAPI_MakeSphere.hxx"
#include "BRep_Builder.hxx"
#include "BRepBuilderAPI_MakeEdge.hxx"
#include "BRepBuilderAPI_MakeWire.hxx"
#include "BRepBuilderAPI_MakeFace.hxx"
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Elips.hxx>

//=====================================================================
// Add a circle to CAD hook
//=====================================================================
PyObject* K_OCC::addEllipse(PyObject* self, PyObject* args)
{
  PyObject* hook; 
  E_Float xc, yc, zc, ax, ay, az, R1, R2;
  E_Int makeFace;
  char* name;
  if (!PYPARSETUPLE_(args, O_ TRRR_ TRRR_ RR_ I_ S_, &hook, &xc, &yc, &zc, 
    &ax, &ay, &az, &R1, &R2, &makeFace, &name)) return NULL;

  GETPACKET; 
  GETSHAPE;

  if (R1 < 0.0 || R2 < 0.0) 
  {
    PyErr_SetString(PyExc_TypeError,
                    "addEllipse: R1 and R2 must be positives.");
    return NULL;

  }

  /* new ellipse */
  gp_Pnt pc(xc, yc, zc); // Center
  gp_Dir normal(ax, ay, az); // Normal vector
  gp_Ax2 axis(pc, normal);

  gp_Elips* ellipse;
  if (R1 >= R2)
  {
    ellipse = new gp_Elips(axis, R1, R2);
  }
  else
  {
    // R1 < R2: rotate the coordinate system 90 degrees around its normal axis
    // so that the new XAxis points along the larger radius direction (theR2).
    gp_Ax2 axis2(axis);
    axis2.Rotate(axis.Axis(), K_CONST::E_PI_2);
    ellipse = new gp_Elips(axis2, R2, R1);
  }

  TopoDS_Edge edge = BRepBuilderAPI_MakeEdge(*ellipse);
  TopoDS_Wire wire = BRepBuilderAPI_MakeWire(edge);
  TopoDS_Face face = BRepBuilderAPI_MakeFace(wire);

#ifdef USEXCAF

  BRep_Builder builder;
  TopoDS_Compound compound;
  builder.MakeCompound(compound);
  builder.Add(compound, wire);
  if (makeFace == 1) builder.Add(compound, face);
  
  GETDOC;
  addShape2OCAF(compound, name, *doc);
  TopoDS_Shape* newshp = copyOCAF2TopShape(*doc);
  delete shape;
  SETSHAPE(newshp);
  Py_INCREF(Py_None);
  return Py_None;

#else

  GETMAPSURFACES;
  GETMAPEDGES;

  // Rebuild a single compound
  BRep_Builder builder;
  TopoDS_Compound compound;
  builder.MakeCompound(compound);
    
  for (E_Int i = 1; i <= surfaces.Extent(); i++)
  {
    TopoDS_Face F = TopoDS::Face(surfaces(i));
    builder.Add(compound, F);
  }
  for (E_Int i = 1; i <= edges.Extent(); i++)
  {
    TopoDS_Edge E = TopoDS::Edge(edges(i));
    builder.Add(compound, E);
  }
  if (makeFace == 1) builder.Add(compound, face);
  else builder.Add(compound, wire);
  
  TopoDS_Shape* newshp = new TopoDS_Shape(compound);
    
  delete shape;
  delete ellipse;
  SETSHAPE(newshp);

  printf("INFO: after addEllipse: Nb edges=%d\n", se->Extent());
  printf("INFO: after addEllipse: Nb faces=%d\n", sf->Extent());
  
  Py_INCREF(Py_None);
  return Py_None;

#endif
}
