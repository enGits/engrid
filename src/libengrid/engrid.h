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
#ifndef engrid_H
#define engrid_H

//#ifdef VTK_VERSION_LESS_THAN_6_1
//#define vtkRenderingCore_AUTOINIT 4(vtkInteractionStyle,vtkRenderingFreeType,vtkRenderingFreeTypeOpenGL,vtkRenderingOpenGL)
//#else
//#include <vtkAutoInit.h>
//VTK_MODULE_INIT(vtkRenderingOpenGL);
//#endif

#include <QMessageBox>
#include <QtDebug>
#include <QString>
#include <QDate>
#include <QApplication>
#include <QTextStream>

#include <vtkIdList.h>
#include <vtkSmartPointer.h>
#include <vtkLongArray.h>
#include <vtkLongLongArray.h>
#include <vtkIntArray.h>
#include <vtkDoubleArray.h>
#include <vtkSignedCharArray.h>
#include <vtkAbstractArray.h>
#include <vtkDataArray.h>
#include <vtkDataSetAttributes.h>
#include <vtkUnstructuredGrid.h>
#include <vtkUnsignedCharArray.h>
#include <vtkTypeTraits.h>

#include <algorithm>
#include <cstring>
#include <vector>

#include "error.h"
#include "math/mathvector.h"
#include "math/smallsquarematrix.h"
#include "geometrytools.h"
#include "containertricks.h"
#include "egcontainers.h"

// #include "engrid_version.h" //Moved this to the only place where it was being used for now...

// #ifdef WIN32
// typedef vtkLongLongArray vtkLongArray_t;
// #else

// #include <limits.h>
// #if ( __WORDSIZE == 64 )
// typedef vtkLongArray vtkLongArray_t;
// #else
// typedef vtkLongLongArray vtkLongArray_t;
// #endif

// #endif

typedef vtkLongLongArray vtkLongArray_t;
typedef vtkSignedCharArray vtkCharArray_t;

#define EG_ERR_RETURN(TXT) \
{ \
  QString line; \
  line.setNum(__LINE__); \
  QString txt = QString(TXT) + "\n\nfile: " + __FILE__ + "\nline:" + line + "\n\n"; \
  Error err; \
  err.setText(txt); \
  err.setType(Error::ExitOperation); \
  QApplication::restoreOverrideCursor(); \
  throw err; \
};

#define EG_ERR_DISPLAY(TXT) \
{ \
QString line; \
line.setNum(__LINE__); \
QString txt = QString(TXT) + "\n\nfile: " + __FILE__ + "\nline:" + line + "\n\n"; \
Error err; \
err.setText(txt); \
err.setType(Error::ExitOperation); \
err.display(); \
};

#ifdef QT_DEBUG
#define EG_BUG \
{ \
  QString line; \
  line.setNum(__LINE__); \
  QString txt = "This seems to be a bug in enGrid"; \
  txt += QString("\n\nfile: ") + __FILE__ + "\nline:" + line + "\n\n"; \
  qWarning()<<txt; \
  abort(); \
};
#else
#define EG_BUG  \
{ \
  QString line; \
  line.setNum(__LINE__); \
  QString txt = "This seems to be a bug in enGrid"; \
  txt += QString("\n\nfile: ") + __FILE__ + "\nline:" + line + "\n\n"; \
  Error err; \
  err.setText(txt); \
  err.setType(Error::ExitOperation); \
  throw err; \
};
#endif


#define EG_ERR_STOP(TXT) \
{ \
  QString line; \
  line.setNum(__LINE__); \
  QString txt = QString(TXT) + "\n\nfile: " + __FILE__ + "\nline:" + line + "\n\n"; \
  Error err; \
  err.setText(txt); \
  err.setType(Error::ExitProgram); \
  throw err; \
};

#define EG_VTKSP(TYPE,VAR) vtkSmartPointer<TYPE> VAR = vtkSmartPointer<TYPE>::New();

/**
 * The name of a VTK data type, for the type-mismatch message of EG_VTKDCC / EG_VTKDCN.
 */
inline QString egVtkTypeName(int t)
{
  switch (t) {
    case VTK_VOID:               return "VTK_VOID";
    case VTK_BIT:                return "VTK_BIT";
    case VTK_CHAR:               return "VTK_CHAR";
    case VTK_SIGNED_CHAR:        return "VTK_SIGNED_CHAR";
    case VTK_UNSIGNED_CHAR:      return "VTK_UNSIGNED_CHAR";
    case VTK_SHORT:              return "VTK_SHORT";
    case VTK_UNSIGNED_SHORT:     return "VTK_UNSIGNED_SHORT";
    case VTK_INT:                return "VTK_INT";
    case VTK_UNSIGNED_INT:       return "VTK_UNSIGNED_INT";
    case VTK_LONG:               return "VTK_LONG";
    case VTK_UNSIGNED_LONG:      return "VTK_UNSIGNED_LONG";
    case VTK_FLOAT:              return "VTK_FLOAT";
    case VTK_DOUBLE:             return "VTK_DOUBLE";
    case VTK_ID_TYPE:            return "VTK_ID_TYPE";
    case VTK_STRING:             return "VTK_STRING";
    case VTK_LONG_LONG:          return "VTK_LONG_LONG";
    case VTK_UNSIGNED_LONG_LONG: return "VTK_UNSIGNED_LONG_LONG";
  }
  return QString::number(t);
}

/**
 * Look up a data array by name with an index hint. VTK compares the name against every array of the
 * attribute set on each lookup; the hint (one per call site of EG_VTKDCC / EG_VTKDCN) makes that one
 * comparison in the usual case. It is verified by name, so a re-ordered or replaced array set falls
 * back to the full lookup and refreshes the hint.
 */
inline vtkDataArray* egGetDataArray(vtkDataSetAttributes *dsa, const char *name, int &hint)
{
  if (hint >= 0 && hint < dsa->GetNumberOfArrays()) {
    vtkAbstractArray *a = dsa->GetAbstractArray(hint);
    if (a) {
      const char *n = a->GetName();
      if (n && std::strcmp(n, name) == 0) {
        return vtkArrayDownCast<vtkDataArray>(a);
      }
    }
  }
  return dsa->GetArray(name, hint);
}

/**
 * Get an automatically casted pointer to a cell data array of a grid
 * (vtkUnstructuredGrid). The cast is VTK's fast down cast (array type and value type), which is what
 * a dynamic_cast established for these array classes.
 * @param TYPE the type to cast to; examples are: vtkLongArray_t, vtkDoubleArray, ...
 * @param VAR  the name for the C++ pointer variable
 * @param GRID a pointer to the vtkUnstructuredGrid
 * @param NAME the sybolic name of the data array; for example "cell_index"
 */
#define EG_VTKDCC(TYPE,VAR,GRID,NAME) \
TYPE *VAR = NULL; \
{ \
  static int eg_array_hint_ = -1; \
  vtkDataArray *eg_array_ = egGetDataArray(GRID->GetCellData(), NAME, eg_array_hint_); \
  if (eg_array_) { \
    VAR = vtkArrayDownCast<TYPE>(eg_array_); \
    if (!VAR) { \
      EG_ERR_RETURN(QString("type mismatch (") + egVtkTypeName(eg_array_->GetDataType()) + ")"); \
    } \
  } else { \
    EG_ERR_RETURN(QString("array '") + NAME + "' does not exist."); \
  } \
};

/**
 * Get an automatically casted pointer to a node data array of a grid
 * (vtkUnstructuredGrid).
 * @param TYPE the type to cast to; examples are: vtkLongArray_t, vtkDoubleArray, ...
 * @param VAR  the name for the C++ pointer variable
 * @param GRID a pointer to the vtkUnstructuredGrid
 * @param NAME the sybolic name of the data array; for example "node_index"
 */
#define EG_VTKDCN(TYPE,VAR,GRID,NAME) \
TYPE *VAR = NULL; \
{ \
  static int eg_array_hint_ = -1; \
  vtkDataArray *eg_array_ = egGetDataArray(GRID->GetPointData(), NAME, eg_array_hint_); \
  if (eg_array_) { \
    VAR = vtkArrayDownCast<TYPE>(eg_array_); \
    if (!VAR) { \
      EG_ERR_RETURN(QString("type mismatch (") + egVtkTypeName(eg_array_->GetDataType()) + ")"); \
    } \
  } else { \
    EG_ERR_RETURN(QString("array '") + NAME + "' does not exist."); \
  } \
};

#define EG_STDINTERSLOT(OPER) \
OPER *oper = NULL; \
try { \
  oper = new OPER(); \
} catch (Error err) { \
  err.display(); \
} \
if (oper) { \
  (*oper)(); \
  oper->del(); \
  if(m_Grid->GetNumberOfPoints()) updateBoundaryCodes(false); \
  updateActors(); \
} \

#define EG_STDSLOT(OPER) \
OPER *oper = NULL; \
try { \
  oper = new OPER(); \
} catch (Error err) { \
  err.display(); \
} \
if (oper) { \
  oper->setLockGui(); \
  (*oper)(); \
  oper->del(); \
} \

#define EG_STDREADERSLOT(OPER) \
OPER *oper = new OPER(); \
(*oper)(); \
oper->del(); \
if(m_Grid->GetNumberOfPoints()) updateBoundaryCodes(true); \
if(m_Grid->GetNumberOfCells()) reportGeometryHealth(); \
updateActors(); \
updateStatusBar(); \
zoomAll();

#define EG_STDCONNECT(OPER) \
connect(ui.action ## OPER, SIGNAL(triggered()), this, SLOT(call ## OPER ()));

#define DUMMY_VAR(X) X = X

/**
  * Perform a loop over all cells of a grid.
  * @param ID_CELL the cell index iteration variable
  * @param GRID a pointer to the vtkUnstructuredGrid
  */
#define EG_FORALL_CELLS(ID_CELL, GRID) for (vtkIdType ID_CELL = 0; ID_CELL < GRID->GetNumberOfCells(); ++ID_CELL)

/**
  * Perform a loop over all nodes of a grid.
  * @param ID_NODE the node index iteration variable
  * @param GRID a pointer to the vtkUnstructuredGrid
  */
#define EG_FORALL_NODES(ID_NODE, GRID) for (vtkIdType ID_NODE = 0; ID_NODE < GRID->GetNumberOfPoints(); ++ID_NODE)

/**
 * The type of a cell. For a vtkUnstructuredGrid this reads the types array directly (what GetCellType()
 * does behind a virtual call which the mesher makes some hundred million times); everything else goes
 * through GetCellType().
 */
inline int egCellType(vtkUnstructuredGrid *grid, vtkIdType id_cell)
{
  return grid->GetCellTypesArray()->GetValue(id_cell);
}

template <class GRID_T>
inline int egCellType(const GRID_T &grid, vtkIdType id_cell)
{
  return grid->GetCellType(id_cell);
}

/**
 * The points of a cell, copied into a stack buffer (the heap is used only beyond 32 points).
 * EG_GET_CELL used to allocate a vtkIdList and a std::vector for every cell it looked at, which was a
 * quarter of the surface mesher's time.
 */
class EgCellPoints
{
  enum { STACK = 32 };
  vtkIdType              m_Stack[STACK];
  std::vector<vtkIdType> m_Heap;
  vtkIdType             *m_Pts;
  vtkIdType              m_Num;

public:

  template <class GRID_T>   // a raw or a smart pointer to the grid
  EgCellPoints(const GRID_T &grid, vtkIdType id_cell)
  {
    vtkIdType        npts = 0;
    vtkIdType const *cpts = NULL;
    grid->GetCellPoints(id_cell, npts, cpts);
    m_Num = npts;
    if (npts <= STACK) {
      m_Pts = m_Stack;
    } else {
      m_Heap.resize(npts);
      m_Pts = m_Heap.data();
    }
    std::copy(cpts, cpts + npts, m_Pts);
  }

  vtkIdType  size() const { return m_Num; }
  vtkIdType* data()       { return m_Pts; }
};

/**
 * Read-only access to the connectivity of the cells of a grid without a copy per cell, for sweeps over
 * all cells (the partition tables). Valid while the grid is not modified; with 64-bit connectivity
 * storage the pointers go straight into VTK's arrays, otherwise VTK's per-cell access is used and the
 * pointer is valid until the next call.
 */
class EgCellArrayView
{
  vtkCellArray    *m_Cells;
  const vtkIdType *m_Offsets;
  const vtkIdType *m_Conn;
  bool             m_Direct;

public:

  EgCellArrayView(vtkUnstructuredGrid *grid)
  {
    m_Cells   = grid->GetCells();
    m_Offsets = NULL;
    m_Conn    = NULL;
    m_Direct  = m_Cells && m_Cells->IsStorage64Bit() && sizeof(vtkTypeInt64) == sizeof(vtkIdType) && m_Cells->GetNumberOfCells() > 0;
    if (m_Direct) {
      m_Offsets = reinterpret_cast<const vtkIdType*>(m_Cells->GetOffsetsArray64()->GetPointer(0));
      m_Conn    = reinterpret_cast<const vtkIdType*>(m_Cells->GetConnectivityArray64()->GetPointer(0));
    }
  }

  void get(vtkIdType id_cell, vtkIdType &num_pts, const vtkIdType *&pts) const
  {
    if (m_Direct) {
      num_pts = m_Offsets[id_cell + 1] - m_Offsets[id_cell];
      pts     = m_Conn + m_Offsets[id_cell];
    } else {
      m_Cells->GetCellAtId(id_cell, num_pts, pts);
    }
  }
};

/**
  * Get the type and the nodes of a cell.
  * The following variables are created:
  * - num_pts (number of points)
  * - pts (array with the points; a copy, so the grid may be modified while it is in use)
  * - type_cell (VTK type of the cell)
  * @param ID_CELL the cell index
  * @param GRID a pointer to the vtkUnstructuredGrid
  */
#define EG_GET_CELL(ID_CELL, GRID) \
  vtkIdType type_cell = egCellType(GRID, ID_CELL); \
  EgCellPoints eg_cell_points_(GRID, ID_CELL); \
  vtkIdType num_pts = eg_cell_points_.size(); \
  vtkIdType *pts = eg_cell_points_.data();

/**
  * EG_GET_CELL which also leaves the points in a vtkIdList (ptIds), for the few places that hand
  * the list on to InsertNextCell(). Allocates; not for loops over many cells.
  */
#define EG_GET_CELL_IDLIST(ID_CELL, GRID) \
  vtkSmartPointer<vtkIdList> ptIds = vtkSmartPointer<vtkIdList>::New(); \
  vtkIdType type_cell = GRID->GetCellType(ID_CELL); \
  GRID->GetCellPoints(ID_CELL, ptIds); \
  vtkIdType num_pts = ptIds->GetNumberOfIds(); \
  std::vector<vtkIdType> pts(num_pts); \
  for (int i_pts = 0; i_pts < num_pts; ++i_pts) { \
    pts[i_pts] = ptIds->GetId(i_pts); \
  }


#define EG_LARGE_REAL 1e99

#define EG_STOPDATE(STOP_DATE) \
  QDate stop_date = QDate::fromString(STOP_DATE, "yyyy-MM-dd"); \
  if (stop_date <= QDate::currentDate()) { \
    EG_ERR_RETURN(QString("This feature is not supported after ") + STOP_DATE); \
  } \

inline double sqr(double x) { return x*x; }

template <class T>
inline T sign1(T t) {
  if (t >= 0) return 1;
  return -1;
}

inline int factorial_rec(int num)
{
  if (num<=1)
    return 1;
  return factorial_rec(num-1)*num; // recursive call
}

inline int factorial_it(int num)
{
  int result=1;
  for (int i=1; i<=num; ++i)
    result=result*i;
  return result;
}

inline int N_Combinations(int N,int k)
{
  return(factorial_rec(N)/(factorial_rec(N-k)*factorial_rec(k)));
}

inline int N_Permutations(int N,int k)
{
  return(factorial_rec(N)/(factorial_rec(N-k)));
}

#define LINE_STR "=================" << endl;

#define USE(X) X=X

template <class T>
struct SortedPair
{
  T v1, v2;
  SortedPair();
  SortedPair(T v1, T v2);
  bool operator==(const SortedPair<T>& P) const{ return (v1 == P.v1) && (v2 == P.v2); }
  bool operator<(const SortedPair<T>& P) const;
  bool operator>(const SortedPair<T>& P) const { return !operator<(P); }

};

template <class T>
SortedPair<T>::SortedPair(T v1, T v2)
{
  if (v1 > v2) {
    this->v1 = v2;
    this->v2 = v1;
  } else {
    this->v1 = v1;
    this->v2 = v2;
  }
}

template <class T>
SortedPair<T>::SortedPair()
{
  v1 = 0;
  v2 = 0;
}

template <class T>
bool SortedPair<T>::operator<(const SortedPair<T>& P) const
{
  if (v1 < P.v1) {
    return true;
  } else if (v1 == P.v1) {
    return v2 < P.v2;
  }
  return false;
}

template <class T>
inline size_t qHash(const SortedPair<T> &P, size_t seed = 0)
{
  uint h1 = uint(qHash(P.v1));
  uint h2 = uint(qHash(P.v2));
  return size_t(((h1 << 16) | (h1 >> 16)) ^ h2) ^ seed;
}

template<class C>
inline vtkSmartPointer<vtkIdList> idListFromVector(const C& c)
{
  vtkSmartPointer<vtkIdList> id_list = vtkSmartPointer<vtkIdList>::New();
  id_list->SetNumberOfIds(c.size());
  for (int i = 0; i < c.size(); ++i) {
    id_list->SetId(i, c[i]);    
  }
  return id_list;
}


#endif
