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
// Fill hole from edges
#include "occ.h"

#include "TopoDS.hxx"
#include "BRep_Tool.hxx"
#include "TopExp.hxx"
#include "TopExp_Explorer.hxx"
#include "TopTools_IndexedMapOfShape.hxx"
#include "ShapeBuild_ReShape.hxx"
#include "BRep_Builder.hxx"
#include "BRepBuilderAPI_MakeWire.hxx"
#include "BRepBuilderAPI_MakeFace.hxx"
#include "StdFail_NotDone.hxx"
#include "BRepFill_Filling.hxx"
#include "ShapeUpgrade_ShapeDivideContinuity.hxx"
#include "BRepBuilderAPI_Sewing.hxx"
#include "BRepCheck_Analyzer.hxx"

//=====================================================================
// Fill hole in CAD
// when continuity > 0, you have to add support faces.
//=====================================================================
PyObject* K_OCC::fillHole(PyObject* self, PyObject* args)
{
  PyObject* hook; PyObject* listEdges; PyObject* listFaces; E_Int continuity;
  char* name;
  if (!PYPARSETUPLE_(args, OOO_ I_ S_, &hook, &listEdges, &listFaces, &continuity, &name)) return NULL;

  GETPACKET;
  GETSHAPE;
  GETMAPEDGES;
  GETMAPSURFACES;

  E_Int nEdges = edges.Extent();
  E_Int* tag = new E_Int [nEdges];
  for (E_Int i = 0; i < nEdges; i++) tag[i] = 0;

  // get edges and make a wire
  BRepBuilderAPI_MakeWire wireMaker;
  for (E_Int no = 0; no < PyList_Size(listEdges); no++)
  {
    PyObject* noEdgeO = PyList_GetItem(listEdges, no);
    E_Int noEdge = PyInt_AsLong(noEdgeO);
    tag[noEdge-1] = 1;
    if (noEdge < 0 && noEdge >= -nEdges)
    {
      const TopoDS_Edge& E = TopoDS::Edge(edges(-noEdge));
      E.Reversed();  
      wireMaker.Add(E);
    }
    else if (noEdge > 0 && noEdge <= nEdges)
    {
      const TopoDS_Edge& E = TopoDS::Edge(edges(noEdge));
      wireMaker.Add(E);
    }
    else printf("Warning: fillHole: invalid input edges.\n");
  }

  // Build wire
  TopoDS_Wire myWire;
  bool fail = false;
  try 
  {
    myWire = wireMaker.Wire();
    //myWire.Reversed();
  } catch (StdFail_NotDone& e) { fail = true; }
  if (fail) 
  {
    PyErr_SetString(PyExc_TypeError, "fillHole: input is not a wire.");  
    return NULL;
  }
  
  TopoDS_Face F;
  GeomAbs_Shape crit;
  if (continuity == 0) crit = GeomAbs_C0;
  else if (continuity == 1) crit = GeomAbs_C1;
  else if (continuity == 2) crit = GeomAbs_C2;

  // Build face from wire (C0). Use make face
  if (continuity == 0)
  {
    try {
      BRepBuilderAPI_MakeFace faceMaker(myWire, Standard_False);
      //faceMaker.Add(myWire);
      F = faceMaker.Face();

      if (not faceMaker.IsDone())
      {
        fail = true;
        //PyErr_SetString(PyExc_TypeError, "fillHole: fail to generate face (notDone).");  
        //return NULL;
      }
    } catch (StdFail_NotDone& e) { fail = true; }
    if (fail) 
    {
      PyErr_SetString(PyExc_TypeError, "fillHole: fail to generate face (notDone).");  
      return NULL;
    }
  }

  // build Face with brepfill - only for C0 for now
  if (continuity > 0)
  {
    // Parameters: Degree=3, NbPtsOnCur=15, NbIter=2, Anisotropie=false,
    //             Tol2d=1e-5, Tol3d=1e-4, TolAng=1e-2, TolCurv=1e-1, MaxDeg=8, MaxSeg=9
    BRepFill_Filling filler(3, 15, 2);

    try 
    {
      for (E_Int no = 0; no < PyList_Size(listEdges); no++)
      {
        PyObject* noEdgeO = PyList_GetItem(listEdges, no);
        E_Int noEdge = PyInt_AsLong(noEdgeO);
        //PyObject* noFaceO = PyList_GetItem(listFaces, no); // support face
        //E_Int noFace = PyInt_AsLong(noFaceO);
        //const TopoDS_Face& supportF = TopoDS::Face(surfaces(noFace));

        if (noEdge < 0 && noEdge >= -nEdges)
        {
          const TopoDS_Edge& E = TopoDS::Edge(edges(-noEdge));
          E.Reversed();  
          //filler.Add(E, supportF, GeomAbs_G1, true);
          //filler.Add(E, GeomAbs_G1, true);
          filler.Add(E, GeomAbs_C0, true);
        }
        else if (noEdge > 0 && noEdge <= nEdges)
        {
          const TopoDS_Edge& E = TopoDS::Edge(edges(noEdge));
          //filler.Add(E, supportF, GeomAbs_G1, true);
          //filler.Add(E, GeomAbs_G1, true);
          filler.Add(E, GeomAbs_C0, true);
        }
        else printf("Warning: fillHole: invalid input edge.\n");
      }
      filler.Build();
      if (not filler.IsDone()) { fail = true; }
      else 
      { 
        F = filler.Face();
        if (F.IsNull()) fail = true;
      }
    }
    catch (StdFail_NotDone& e) { fail = true; }
    catch (Standard_Failure& e) { fail = true; }

    // quality check
    if (BRepCheck_Analyzer(F).IsValid()) 
    {
      printf("Info: fillHole: face create with max error %g.\n", filler.G0Error());
    } 
    else 
    {
      printf("Warning: fillHole: resulting face is invalid.\n");
      fail = true;
    }

    if (fail)
    {
      PyErr_SetString(PyExc_TypeError, "fillHole: fail to generate face (notDone).");  
      return NULL;
    }
  }

#ifdef USEXCAF

  BRep_Builder builder;
  TopoDS_Compound compound;
  builder.MakeCompound(compound);
  builder.Add(compound, F);
  
  GETDOC;
  addShape2OCAF(compound, name, *doc);
  TopoDS_Shape* newshp = copyOCAF2TopShape(*doc);
  delete shape;
  SETSHAPE(newshp);
  Py_INCREF(Py_None);
  return Py_None;

#else

  // Add face to shape
  TopoDS_Shape* newshp = NULL;

  TopoDS_Compound shc;
  BRep_Builder builder;
  builder.MakeCompound(shc);
  for (E_Int i = 0; i < edges.Extent(); i++)
  {
    if (tag[i] == 0) builder.Add(shc, edges(i+1));
  }
  for (E_Int i = 0; i < surfaces.Extent(); i++)
  {
    builder.Add(shc, surfaces(i+1));
  }
  builder.Add(shc, F); // This add also the wire the face is built on
  
  // a posteriori continuity improvement - no success for now (deactivated)
  if (continuity > 4)
  {
    printf("Info: fillHole: imposing C" SF_D_ " continuity.\n", continuity);
    ShapeUpgrade_ShapeDivideContinuity shapeDivider(shc);
    shapeDivider.SetBoundaryCriterion(crit);
    shapeDivider.SetSurfaceCriterion(crit);
    shapeDivider.Perform(Standard_True);
    TopoDS_Shape sh = shapeDivider.Result();
    newshp = new TopoDS_Shape(sh);
  }
  else
  {
    //BRepBuilderAPI_Sewing sewer;
    //sewer.Add(shc);
    //sewer.Perform();
    //newshp = new TopoDS_Shape(sewer.SewedShape());
    newshp = new TopoDS_Shape(shc);
  }

  // export
  delete shape;
  SETSHAPE(newshp);

  delete [] tag;

  printf("INFO: after fillHole: Nb edges=%d\n", se->Extent());
  printf("INFO: after fillHole: Nb faces=%d\n", sf->Extent());

  Py_INCREF(Py_None);
  return Py_None;
#endif
}
