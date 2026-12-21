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
// reverse shape
#include "occ.h"

#include "TopoDS.hxx"
#include "BRep_Tool.hxx"
#include "ShapeAnalysis.hxx"
#include "BRepAdaptor_Curve.hxx"
#include "TopExp.hxx"
#include "TopExp_Explorer.hxx"
#include "TopTools_IndexedMapOfShape.hxx"
#include "ShapeUpgrade_FaceDivide.hxx"
#include "ShapeUpgrade_ShapeDivideArea.hxx"
#include "ShapeUpgrade_ShapeDivideClosed.hxx"
#include "ShapeUpgrade_ClosedFaceDivide.hxx"
#include "ShapeUpgrade_SplitSurfaceArea.hxx"
#include "TColGeom_SequenceOfSurface.hxx"
#include "ShapeExtend_CompositeSurface.hxx"
#include "ShapeBuild_ReShape.hxx"
#include "BRep_Builder.hxx"
#include "ShapeUpgrade_ShapeDivideClosedEdges.hxx"
#include "BRepBuilderAPI_Sewing.hxx"
#include "BRepBuilderAPI_MakeEdge.hxx"

//=====================================================================
// Reverse edges/faces
// method=0, by edge or face
// method=1, by shape
//=====================================================================
PyObject* K_OCC::reverse(PyObject* self, PyObject* args)
{
  PyObject* hook; 
  PyObject* listFaces; PyObject* listEdges;
  E_Int method;
  if (!PYPARSETUPLE_(args, O_ OO_ I_, &hook, &listFaces, &listEdges, &method)) return NULL;

  GETPACKET;
  GETSHAPE;
  GETMAPEDGES;
  GETMAPSURFACES;
  
  if (method == 0) // by edge/face
  {
    std::vector<E_Int> tage;
    K_OCC::getEdgeTag(*shape, listEdges, tage);
    std::vector<E_Int> tagf;
    K_OCC::getFaceTag(*shape, listFaces, tagf);

    BRep_Builder builder;
    TopoDS_Compound shc;
    builder.MakeCompound(shc);

    if (surfaces.Extent() == 0) // top shape is made of edges only
    {
      for (E_Int i = 0; i < edges.Extent(); i++)
      {
        TopoDS_Edge E = TopoDS::Edge(edges(i+1));
        if (tage[i] == 1)
        {
          //E.Orientation(TopAbs::Complement(E.Orientation()));
          //E = TopoDS::Edge(E.Reversed());
          Standard_Real first, last;
          Handle(Geom_Curve) curve = BRep_Tool::Curve(E, first, last);
          Handle(Geom_Curve) revCurve = curve->Reversed();
          Standard_Real rfirst = curve->ReversedParameter(last);
          Standard_Real rlast = curve->ReversedParameter(first);
          E = BRepBuilderAPI_MakeEdge(revCurve, rfirst, rlast);
        }
        builder.Add(shc, E);
      }
    }
    else // top shape is made of surface with depending edges
    {
      for (E_Int i = 0; i < surfaces.Extent(); i++)
      {
        TopoDS_Face F = TopoDS::Face(surfaces(i+1));
        if (tagf[i] == 1)
        {
          F.Orientation(TopAbs::Complement(F.Orientation()));
        }
        builder.Add(shc, F);
      }
    }
    TopoDS_Shape* newshp = new TopoDS_Shape(shc);
    delete shape;
    SETSHAPE(newshp);
  }
  else if (method == 1) // by shape reverse
  {
    TopoDS_Shape* newshp = NULL; 
    if (listFaces == Py_None)
    {
      newshp = new TopoDS_Shape(shape->Reversed());
    }
    else
    {
      E_Int nfaces = PyList_Size(listFaces);
      // Build a compound
      BRep_Builder builder;
      TopoDS_Compound shc;
      builder.MakeCompound(shc);
      E_Int nf = surfaces.Extent();
      std::vector<E_Int> nos(nf);
      for (E_Int i = 0; i < nf; i++) nos[i] = -1;
      
      for (E_Int no = 0; no < nfaces; no++)
      {
        PyObject* noFaceO = PyList_GetItem(listFaces, no);
        E_Int noFace = PyInt_AsLong(noFaceO);
        nos[noFace-1] = no;
        const TopoDS_Face& F = TopoDS::Face(surfaces(noFace));
        builder.Add(shc, F);
      }

      TopoDS_Shape shp = TopoDS_Shape(shc); 
      shp = shp.Reversed();

      // Rebuild
      TopTools_IndexedMapOfShape surfaces2;
      TopExp::MapShapes(shp, TopAbs_FACE, surfaces2);  

      BRep_Builder builder2;
      TopoDS_Compound shc2;
      builder2.MakeCompound(shc2);
      for (E_Int i = 0; i < nf; i++)
      {
        if (nos[i] == -1)
        {
          const TopoDS_Face& F = TopoDS::Face(surfaces(i+1));
          builder2.Add(shc2, F);
        }
        else
        {
          const TopoDS_Face& F = TopoDS::Face(surfaces2(nos[i]+1));
          builder2.Add(shc2, F);
        }
      }

      BRepBuilderAPI_Sewing sewer(1.e-6);
      sewer.Add(shc2);
      sewer.Perform();
      newshp = new TopoDS_Shape(sewer.SewedShape());
    }

    // export
    delete shape;
    SETSHAPE(newshp);

    printf("INFO: after reverse: Nb edges=%d\n", se->Extent());
    printf("INFO: after reverse: Nb faces=%d\n", sf->Extent());
  }

  Py_INCREF(Py_None);
  return Py_None;
}
