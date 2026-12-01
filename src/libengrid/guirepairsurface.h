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
#ifndef GUIREPAIRSURFACE_H
#define GUIREPAIRSURFACE_H

#include "dialogoperation.h"
#include "ui_guirepairsurface.h"

/**
 * @brief the dialog of the repair stage (Mesh -> Repair surface): SurfaceRepair on the current grid with the case's
 *        surface settings -- the same operation as "engrid --batch ... --repair"
 *
 * The shells are classified, every overlap group united, the faces buried in another shell removed, the rims
 * stitched and every code split at its feature edges; shells with buried faces are remeshed first with the case's
 * settings (so the rules of the mesh parameters should be set before). The repaired surface replaces the grid and
 * becomes the geometry (the CAD interface is stored anew); the health report of the result is printed.
 */
class GuiRepairSurface : public DialogOperation<Ui::GuiRepairSurface, Operation>
{

protected: // methods

  virtual void before();
  virtual void operate();

};

#endif // GUIREPAIRSURFACE_H
