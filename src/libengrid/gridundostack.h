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
#ifndef gridundostack_H
#define gridundostack_H

#include <QList>
#include <QString>
#include <vtkSmartPointer.h>
#include <vtkUnstructuredGrid.h>

/**
 * The undo/redo history of the main grid: a snapshot of the grid and of the case's XML (boundary conditions,
 * settings) taken before every operation that changes the grid.
 *
 * Two tiers. The newest snapshots stay in RAM while they fit the RAM budget; with the automatic budget that is
 * half of the memory available at the time of the snapshot, so a large mesh leaves little or no room and the
 * history goes to disk. When a new snapshot does not fit, the oldest RAM snapshots are written to disk (the
 * disk tier), and a grid bigger than the RAM budget is written to disk straight away. The disk tier has its
 * own budget; when it is exceeded the oldest steps of the history are dropped. Without a disk tier (budget 0)
 * the RAM tier is a ring: the oldest steps are dropped instead of spilled.
 */
class GridUndoStack
{

public: // types

  struct Entry
  {
    int     seq;    ///< creation sequence number (the age of the snapshot)
    QString label;  ///< the operation the snapshot was taken before
    QString xml;    ///< the case's XML buffer
    qint64  bytes;  ///< the size of the grid's data
    vtkSmartPointer<vtkUnstructuredGrid> grid;  ///< RAM tier (NULL when the snapshot is on disk)
    QString file;   ///< disk tier (empty when the snapshot is in RAM)
  };

  enum Tier { NoTier = 0, RamTier, DiskTier };

  struct Step   ///< one line of the history for a dialog
  {
    int     seq;
    QString label;
    qint64  bytes;
    Tier    tier;
    int     offset;  ///< < 0: that many undos back to this state, > 0: that many redos forward
  };

private: // attributes

  QList<Entry> m_Undo;        ///< bottom = oldest; top = the state before the last operation
  QList<Entry> m_Redo;        ///< top = the state the next redo restores
  int          m_Seq;
  qint64       m_RamBudget;   ///< bytes, 0 = automatic (half of the available memory)
  qint64       m_DiskBudget;  ///< bytes, 0 = no disk tier
  QString      m_Directory;   ///< where the disk tier lives
  QString      m_RunDir;      ///< this process' own folder inside m_Directory (created on first use)
  bool         m_FsChecked;   ///< the file system of the disk tier has been looked at once

private: // methods

  qint64 ramCap() const;
  qint64 ramTotal() const;
  qint64 diskTotal() const;
  int    numRam() const;
  int    numDisk() const;
  Entry* oldestInRam();
  void   dropOldest();                                   ///< the oldest snapshot of the history goes (the bottom of one of the lists)
  bool   spillOldest();                                  ///< the oldest RAM snapshot moves to the disk tier
  bool   makeRoom(qint64 bytes);                         ///< room in the RAM tier for a snapshot of this size
  bool   ensureRunDir();
  bool   writeFile(Entry &e, vtkUnstructuredGrid *grid);
  bool   readFile(const Entry &e, vtkUnstructuredGrid *grid);
  void   removeFile(Entry &e);
  Tier   store(QList<Entry> &list, vtkUnstructuredGrid *grid, QString xml, QString label, QString &why);
  bool   restore(Entry &e, vtkUnstructuredGrid *grid, QString &why);

public: // methods

  GridUndoStack();
  ~GridUndoStack();

  void setRamBudget(qint64 bytes)  { m_RamBudget  = bytes; }
  void setDiskBudget(qint64 bytes) { m_DiskBudget = bytes; }
  void setDirectory(QString dir)   { m_Directory  = dir; }

  /// snapshot of the grid before an operation; returns the tier it went to (NoTier with the reason in why)
  Tier push(vtkUnstructuredGrid *grid, QString xml, QString label, QString &why);
  int  topSeq() const { return m_Undo.isEmpty() ? 0 : m_Undo.last().seq; }
  /// forget the newest snapshot if it is the given one (an operation that left the grid alone)
  void discard(int seq);

  bool    canUndo()   const { return !m_Undo.isEmpty(); }
  bool    canRedo()   const { return !m_Redo.isEmpty(); }
  QString undoLabel() const { return m_Undo.isEmpty() ? QString() : m_Undo.last().label; }
  QString redoLabel() const { return m_Redo.isEmpty() ? QString() : m_Redo.last().label; }

  /// restore the state before the last operation into grid; the current state (grid, current_xml) becomes the redo step
  bool undo(vtkUnstructuredGrid *grid, QString current_xml, QString &restored_xml, QString &why);
  bool redo(vtkUnstructuredGrid *grid, QString current_xml, QString &restored_xml, QString &why);
  void clear();

  QString summary() const;   ///< one line for the status bar: steps and memory per tier
  QList<Step> steps() const; ///< the whole history in chronological order; the current state sits between offset -1 and +1

  static qint64  availableMemory();                  ///< bytes (MemAvailable of /proc/meminfo on Linux), -1 if unknown
  static qint64  gridBytes(vtkUnstructuredGrid *grid);
  static QString humanSize(qint64 bytes);

};

#endif
