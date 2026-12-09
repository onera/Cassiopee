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

#include "geom.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <set>
#include <vector>

struct Vec3
{
  E_Float x = 0.0, y = 0.0, z = 0.0;

  Vec3(E_Float x_=0.0, E_Float y_=0.0, E_Float z_=0.0) : x(x_), y(y_), z(z_) {}
  Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
  Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
  Vec3 operator*(E_Float s) const { return {x * s, y * s, z * s}; }

  Vec3& operator+=(const Vec3& o) 
  {
    x += o.x;
    y += o.y;
    z += o.z;
    return *this;
  }

  E_Float dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }

  Vec3 cross(const Vec3& o) const 
  {
    return 
    {
      y * o.z - z * o.y,
      z * o.x - x * o.z,
      x * o.y - y * o.x
    };
  }

  E_Float norm() const { return std::sqrt(dot(*this)); }

  Vec3 normalized() const 
  {
    E_Float n = norm();
    return (n > 1e-12) ? Vec3{x / n, y / n, z / n} : Vec3{0.0, 0.0, 0.0};
  }
};

using Mat2 = std::array<std::array<E_Float, 2>, 2>;

struct VertexCurvatureResult 
{
  Mat2 metric_tensor{};  // First fundamental form I
  Mat2 second_form{};    // Second fundamental form II
  E_Float k1 = 0.0;       // Major principal curvature (>= k2)
  E_Float k2 = 0.0;       // Minor principal curvature
  Vec3 dir1{};           // Unit 3D principal direction 1
  Vec3 dir2{};           // Unit 3D principal direction 2
};

// Solve a 5x5 linear system M * x = b using Gaussian elimination 
// with partial pivoting
bool solve5x5(std::array<std::array<E_Float, 5>, 5> M,
              std::array<E_Float, 5> b,
              std::array<E_Float, 5>& x) 
{
  for (E_Int col = 0; col < 5; ++col) 
  {
    E_Int pivot = col;
    E_Float max_val = std::abs(M[col][col]);
    for (E_Int row = col + 1; row < 5; ++row) 
    {
      E_Float val = std::abs(M[row][col]);
      if (val > max_val) 
      {
        max_val = val;
        pivot = row;
      }
    }
    if (max_val < 1.e-12) return false;  // Singular or ill-conditioned

    if (pivot != col) 
    {
      std::swap(M[col], M[pivot]);
      std::swap(b[col], b[pivot]);
    }

    for (E_Int row = col + 1; row < 5; ++row) 
    {
      E_Float factor = M[row][col] / M[col][col];
      for (E_Int k = col; k < 5; ++k) 
      {
        M[row][k] -= factor * M[col][k];
      }
      b[row] -= factor * b[col];
    }
  }

  for (E_Int row = 4; row >= 0; --row) 
  {
    E_Float sum = b[row];
    for (E_Int col = row + 1; col < 5; ++col) 
    {
      sum -= M[row][col] * x[col];
    }
    x[row] = sum / M[row][row];
  }
  return true;
}

// Analytic eigendecomposition of a 2x2 symmetric matrix [[p, q], [q, r]]
// Returns eigenvalues (lam_high >= lam_low) and corresponding eigenvectors
void eigenSym2x2(E_Float p, E_Float q, E_Float r,
                 E_Float& lam_high, E_Float& lam_low,
                 std::array<E_Float, 2>& v_high,
                 std::array<E_Float, 2>& v_low) 
{
  E_Float trace = p + r;
  E_Float diff = p - r;
  E_Float disc = std::sqrt(diff * diff + 4.0 * q * q);

  lam_high = 0.5 * (trace + disc);
  lam_low = 0.5 * (trace - disc);

  if (std::abs(q) > 1.e-12) 
  {
    // Eigenvector for lam_high: (lam_high - r, q)
    E_Float vx = lam_high - r;
    E_Float vy = q;
    E_Float len = std::hypot(vx, vy);
    v_high = {vx / len, vy / len};
    v_low = {-v_high[1], v_high[0]};  // Orthogonal complement
  } 
  else 
  {
    // Already diagonal
    if (p >= r) 
    {
      v_high = {1.0, 0.0};
      v_low = {0.0, 1.0};
    } 
    else 
    {
      v_high = {0.0, 1.0};
      v_low = {1.0, 0.0};
    }
  }
}

// use KCore
std::vector<Vec3> computeVertexNormals(
    const std::vector<Vec3>& vertices,
    const std::vector<std::array<E_Int, 3>>& faces) 
{
  std::vector<Vec3> normals(vertices.size(), {0.0, 0.0, 0.0});

  for (const auto& f : faces) 
  {
    const Vec3& v0 = vertices[f[0]];
    const Vec3& v1 = vertices[f[1]];
    const Vec3& v2 = vertices[f[2]];

    Vec3 face_normal = (v1 - v0).cross(v2 - v0);
    normals[f[0]] += face_normal;
    normals[f[1]] += face_normal;
    normals[f[2]] += face_normal;
  }

  for (auto& n : normals) 
  {
    E_Float len = n.norm();
    n = (len > 1e-12) ? (n * (1.0 / len)) : Vec3{0.0, 0.0, 1.0};
  }
  return normals;
}

std::pair<Vec3, Vec3> buildTangentBasis(const Vec3& n) 
{
  Vec3 ref = (std::abs(n.x) < 0.9) ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
  Vec3 e1 = n.cross(ref).normalized();
  Vec3 e2 = n.cross(e1).normalized();
  return {e1, e2};
}

// use connectVE2VNbgh
std::vector<std::vector<E_Int>> buildOneRingAdjacency(
    size_t num_vertices,
    const std::vector<std::array<E_Int, 3>>& faces) 
{
  std::vector<std::set<E_Int>> nbr_sets(num_vertices);
  for (const auto& f : faces) 
  {
    nbr_sets[f[0]].insert(f[1]);
    nbr_sets[f[0]].insert(f[2]);
    nbr_sets[f[1]].insert(f[0]);
    nbr_sets[f[1]].insert(f[2]);
    nbr_sets[f[2]].insert(f[0]);
    nbr_sets[f[2]].insert(f[1]);
  }

  std::vector<std::vector<E_Int>> adj(num_vertices);
  for (size_t i = 0; i < num_vertices; ++i) 
  {
    adj[i].assign(nbr_sets[i].begin(), nbr_sets[i].end());
  }
  return adj;
}

// main function
std::vector<VertexCurvatureResult> computeMetricAndCurvatures(
    const std::vector<Vec3>& vertices,
    const std::vector<std::array<E_Int, 3>>& faces) 
{
  const size_t nverts = vertices.size();
  std::vector<VertexCurvatureResult> results(nverts);

  auto normals = computeVertexNormals(vertices, faces);
  auto adj = buildOneRingAdjacency(nverts, faces);

  for (size_t i = 0; i < nverts; ++i) 
  {
    const auto& nbrs = adj[i];
    Vec3 e1, e2;
    std::tie(e1, e2) = buildTangentBasis(normals[i]);

    results[i].metric_tensor = {{{1.0, 0.0}, {0.0, 1.0}}};
    results[i].second_form = {{{0.0, 0.0}, {0.0, 0.0}}};
    results[i].dir1 = e1;
    results[i].dir2 = e2;
    results[i].k1 = 1.;
    results[i].k2 = 1.;
    
    if (nbrs.size() < 5) 
    {
      // Need at least 5 neighbors for an overdetermined 5-parameter quadratic fit
      // (If valence is 3 or 4, you can add a small Tikhonov regularization below)
      if (nbrs.size() < 3) continue;
    }

    // Accumulate normal equations: (A^T A) * params = A^T h
    std::array<std::array<E_Float, 5>, 5> ATA{};
    std::array<E_Float, 5> ATh{};

    for (E_Int nbr_idx : nbrs) 
    {
      Vec3 dp = vertices[nbr_idx] - vertices[i];
      E_Float u = dp.dot(e1);
      E_Float v = dp.dot(e2);
      E_Float h = dp.dot(normals[i]);

      std::array<E_Float, 5> row = {0.5 * u * u, u * v, 0.5 * v * v, u, v};

      for (E_Int r = 0; r < 5; ++r) 
      {
        ATh[r] += row[r] * h;
        for (E_Int c = r; c < 5; ++c) 
        {
          ATA[r][c] += row[r] * row[c];
        }
      }
    }

    // Mirror upper triangle to lower triangle + tiny ridge regularization
    // (stabilizes valence-3 / valence-4 vertices cleanly)
    for (E_Int r = 0; r < 5; ++r)
    {
      ATA[r][r] += 1.e-10;
      for (E_Int c = 0; c < r; ++c) 
      {
        ATA[r][c] = ATA[c][r];
      }
    }

    std::array<E_Float, 5> params{};
    if (!solve5x5(ATA, ATh, params)) continue;

    E_Float a = params[0];
    E_Float b = params[1];
    E_Float c = params[2];
    E_Float d = params[3];
    E_Float f = params[4];

    // Tangent partial derivatives at (u=0, v=0)
    Vec3 xu = e1 + normals[i] * d;
    Vec3 xv = e2 + normals[i] * f;

    Mat2 I = {{{xu.dot(xu), xu.dot(xv)},
               {xv.dot(xu), xv.dot(xv)}}};
    Mat2 II = {{{a, b},
                {b, c}}};

    results[i].metric_tensor = I;
    results[i].second_form = II;

    // 2x2 Cholesky decomposition of I = L * L^T:
    // L = [[l00, 0], [l10, l11]]
    if (I[0][0] <= 1.e-14) continue;
    E_Float l00 = std::sqrt(I[0][0]);
    E_Float l10 = I[1][0] / l00;
    E_Float diag1 = I[1][1] - l10 * l10;
    if (diag1 <= 1e-14) continue;
    E_Float l11 = std::sqrt(diag1);

    // Inverse of L:
    // Linv = [[inv00, 0], [inv10, inv11]]
    E_Float inv00 = 1.0 / l00;
    E_Float inv11 = 1.0 / l11;
    E_Float inv10 = -l10 * inv00 * inv11;

    // Symmetric matrix S_sym = Linv * II * Linv^T
    E_Float m00 = inv00 * a;
    E_Float m01 = inv00 * b;
    E_Float m10 = inv10 * a + inv11 * b;
    E_Float m11 = inv10 * b + inv11 * c;

    E_Float s00 = m00 * inv00;
    E_Float s01 = m00 * inv10 + m01 * inv11;
    E_Float s11 = m10 * inv10 + m11 * inv11;

    E_Float k_high = 0.0, k_low = 0.0;
    std::array<E_Float, 2> y_high{}, y_low{};
    eigenSym2x2(s00, s01, s11, k_high, k_low, y_high, y_low);

    // Map back: w = Linv^T * y
    std::array<E_Float, 2> w_high = {
            inv00 * y_high[0] + inv10 * y_high[1],
            inv11 * y_high[1]
        };
    std::array<E_Float, 2> w_low = {
            inv00 * y_low[0] + inv10 * y_low[1],
            inv11 * y_low[1]
        };

    results[i].k1 = k_high;
    results[i].k2 = k_low;

    Vec3 d1 = xu * w_high[0] + xv * w_high[1];
    Vec3 d2 = xu * w_low[0] + xv * w_low[1];

    results[i].dir1 = (d1.norm() > 1e-12) ? d1.normalized() : e1;
    results[i].dir2 = (d2.norm() > 1e-12) ? d2.normalized() : e2;
  }

  return results;
}

// ============================================================================
/* Get the curvature k1, k2, dir1, dir2 of all points */
// ============================================================================
PyObject* K_GEOM::getCurvatureTri(PyObject* self, PyObject* args)
{
  PyObject* array;
  if (!PYPARSETUPLE_(args, O_, &array)) return NULL;

  // Check array
  E_Int im, jm, km;
  FldArrayF* f; FldArrayI* cn;
  char* varString; char* eltType;
  E_Int res =
    K_ARRAY::getFromArray3(array, varString, f, im, jm, km, cn, eltType);
 
  if (res != 1 && res != 2)
  {
    PyErr_SetString(PyExc_TypeError,
                    "getCurvatureTri: array is invalid.");
    return NULL;
  }

  if (res == 1)
  {
    RELEASESHAREDS(array, f);
    PyErr_SetString(PyExc_TypeError,
                    "getCurvatureTri: array must be unstructured.");
    return NULL;
  }

  if (strcmp(eltType, "TRI") != 0)
  {
    PyErr_SetString(PyExc_TypeError,
                    "getCurvatureTri: array must be TRI.");
    return NULL;
  }

  E_Int npts = f->getSize();
  E_Int posx = K_ARRAY::isCoordinateXPresent(varString);
  E_Int posy = K_ARRAY::isCoordinateYPresent(varString);
  E_Int posz = K_ARRAY::isCoordinateZPresent(varString);
  posx++; posy++; posz++;
  E_Float* cx = f->begin(posx);
  E_Float* cy = f->begin(posy);
  E_Float* cz = f->begin(posz);

  std::vector< Vec3 > vertices(npts);
  for (E_Int i = 0; i < npts; i++)
  {
    vertices[i].x = cx[i];
    vertices[i].y = cy[i];
    vertices[i].z = cz[i];
  }

  FldArrayI& cnp = *(cn);
  E_Int ne = cnp.getSize();
  std::vector< std::array<E_Int,3> > faces(ne);
  for (E_Int i = 0; i < ne; i++)
  {
    faces[i][0] = cnp(i,1)-1;
    faces[i][1] = cnp(i,2)-1;
    faces[i][2] = cnp(i,3)-1;
  }

  auto ret = computeMetricAndCurvatures(vertices, faces);
  
  PyObject* tpl = K_ARRAY::buildArray3(11, "x,y,z,k1,k2,d1x,d1y,d1z,d2x,d2y,d2z", npts, ne, "TRI", false, f->getApi());
  FldArrayF* fr; FldArrayI* cnr;
  K_ARRAY::getFromArray3(tpl, fr, cnr);
  FldArrayI& cnrp = *cnr;

  E_Float* f1 = fr->begin(1);
  E_Float* f2 = fr->begin(2);
  E_Float* f3 = fr->begin(3);
  E_Float* f4 = fr->begin(4);
  E_Float* f5 = fr->begin(5);
  E_Float* f6 = fr->begin(6);
  E_Float* f7 = fr->begin(7);
  E_Float* f8 = fr->begin(8);
  E_Float* f9 = fr->begin(9);
  E_Float* f10 = fr->begin(10);
  E_Float* f11 = fr->begin(11);

  for (E_Int i = 0; i < npts; i++)
  {
    f1[i] = cx[i];
    f2[i] = cy[i];
    f3[i] = cz[i];
    f4[i] = ret[i].k1;
    f5[i] = ret[i].k2;
    f6[i] = ret[i].dir1.x;
    f7[i] = ret[i].dir1.y;
    f8[i] = ret[i].dir1.z;
    f9[i] = ret[i].dir2.x;
    f10[i] = ret[i].dir2.y;
    f11[i] = ret[i].dir2.z;
  }

  for (E_Int i = 0; i < ne; i++)
  {
    cnrp(i,1) = faces[i][0]+1;
    cnrp(i,2) = faces[i][1]+1;
    cnrp(i,3) = faces[i][2]+1; 
  }

  RELEASESHAREDU(tpl, fr, cnr);
  RELEASESHAREDU(array, f, cn);
  return tpl;
}