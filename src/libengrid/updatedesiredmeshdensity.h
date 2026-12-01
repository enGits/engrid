// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
// +                                                                      +
// + This file is part of enGrid.                                         +
// +                                                                      +
// + Copyright 2008-2014 enGits GmbH                                      +
// +                                                                      +
// + enGrid is free software: you can redistribute it and/or modify       +
// + it under the terms of the GNU General Public License as published by +
// + the Free Software Foundation, either version 3 of the License, or    +
// + (at your option) any later version.                                  +
// +                                                                      +
// + enGrid is distributed in the hope that it will be useful,            +
// + but WITHOUT ANY WARRANTY; without even the implied warranty of       +
// + MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the        +
// + GNU General Public License for more details.                         +
// +                                                                      +
// + You should have received a copy of the GNU General Public License    +
// + along with enGrid. If not, see <http://www.gnu.org/licenses/>.       +
// +                                                                      +
// ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#ifndef UPDATEDESIREDMESHDENSITY_H
#define UPDATEDESIREDMESHDENSITY_H

#include "surfaceoperation.h"

#include "vertexmeshdensity.h"
#include "edgelengthsourcemanager.h"


/// Update desired mesh density, i.e. the field used for surface meshing

class UpdateDesiredMeshDensity : public SurfaceOperation
{

private: // data types

  struct point_t {
    vec3_t x;
    vec3_t n;
    double L;
    QList<int> idx;
    vtkIdType id_face;
  };

private: //attributes

  QSet<int>                   m_BCs;
  double                      m_GrowthFactor;
  double                      m_MaxEdgeLength;
  double                      m_MinEdgeLength;
  double                      m_NodesPerQuarterCircle;
  double                      m_FeatureResolution2D;
  double                      m_FeatureResolution3D;
  double                      m_FeatureThresholdAngle;
  QVector<double>             m_FeatureSize;
  QVector<bool>               m_Fixed;
  EdgeLengthSourceManager     m_ELSManager;
  bool                        m_OnlySurfaceCells;
  bool                        m_Relaxation;

protected: // methods

  void   computeFeature(const QList<point_t> points, QVector<double> &cl_pre, double res, int restriction_type);
  void   computeFeature2D(QVector<double> &cl_pre);
  void   computeFeature3D(QVector<double> &cl_pre);
  double computeSearchDistance(vtkIdType id_face);
  void   computeExistingLengths();

  /**
   * @brief the radii of curvature for the "nodes per quarter circle" rule, one per node of the partition
   *
   * The input facets give a first value through the CAD interface (CadInterface::computeFacetCurvature, exact on
   * the facets but one linear ramp per facet). On the evolving mesh the value is measured again (Oliver 2026-11-11):
   * a simple node fits the normals of the faces within rho = max(3 h, 2 w) of it (h its mean edge length, w the
   * width of the coplanar input facet it lies on) as a linear field in its tangent plane and takes 1 / (largest eigenvalue of
   * that shape operator); the stencil never crosses a feature node. A node on a feature line (feature or boundary
   * edge type) fits the directions of the line's segments within rho, and within a turn of the threshold angle,
   * against their arc length instead, so a rim circle is resolved by the rule and a straight crease is not held
   * finer than its surroundings. A corner keeps the
   * facet value. Measured 2026-11-11 (curvature_evolving.py): the fit is within 2 % per node on cylinders of 32 and
   * 128 segments, a frustum and a sphere, without smooth projection of the nodes; the floor of two facet widths is
   * what keeps a mesh three times finer than its facets from refining itself (E(2) 0.87 on the 16-gon) and holds the
   * band at a few percent on a stage whose mesh is four times finer than its 32 facets. Where the
   * stencil cannot be had -- fewer than six faces, a line of fewer than three segments, the facet floor beyond the
   * face budget -- the facet value stands.
   */
  void   computeCurvatureRadii(const QVector<double> &R_facet, const QVector<double> &W, QVector<double> &R);

  /**
   * @brief the values the input facets carry, one per node of the partition, through the CAD interfaces
   * @param R_facet  the radius of curvature of the facets (CadInterface::computeFacetCurvature), smallest over the node's cells
   * @param W        the width of the coplanar input facet, largest over the node's cells (the stencil floor of computeCurvatureRadii)
   */
  void   collectFacetValues(QVector<double> &R_facet, QVector<double> &W);
  double radiusFromFaceNormals(vtkIdType id_node, double rho, const QVector<vec3_t> &face_normal, const QVector<vec3_t> &face_centre,
                               const QVector<double> &face_area, const QVector<bool> &face_in_stencil, const QVector<bool> &feature_node,
                               QVector<int> &node_stamp, QVector<int> &face_stamp, int stamp);
  double radiusAlongFeatureLine(vtkIdType id_node, double rho, double h);


public: //methods

  UpdateDesiredMeshDensity();
  virtual void operate();

  void readSettings();
  void setVertexMeshDensityVector(QVector <VertexMeshDensity> const & vmd) { m_VMDvector = vmd; }
  void setMaxEdgeLength(double l) { m_MaxEdgeLength = l; }
  void setMinEdgeLength(double l) { m_MinEdgeLength = l; }
  void setNodesPerQuarterCircle(double N) { m_NodesPerQuarterCircle = N; }
  void setCellGrowthFactor(double cgf) { m_GrowthFactor = cgf; }
  void setVolumeCellsOn() { m_OnlySurfaceCells = false; }
  void setVolumeCellsOff() { m_OnlySurfaceCells = true; }
  void setFeatureResolution2D(double n) { m_FeatureResolution2D = n; }
  void setFeatureResolution3D(double n) { m_FeatureResolution3D = n; }
  void setFeatureThresholdAngle(double a) { m_FeatureThresholdAngle = a; }
  void setRelaxationOff() { m_Relaxation = false; }
  void setRelaxationOn() { m_Relaxation = true; }

};

#endif
