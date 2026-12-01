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
#include "gridundostack.h"

#include <vtkXMLUnstructuredGridReader.h>
#include <vtkXMLUnstructuredGridWriter.h>

#include <QCoreApplication>
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QStorageInfo>

#include <iostream>
#include <unistd.h>

using namespace std;

GridUndoStack::GridUndoStack()
{
  m_Seq        = 0;
  m_RamBudget  = 0;
  m_DiskBudget = 0;
  m_FsChecked  = false;
}

GridUndoStack::~GridUndoStack()
{
  clear();
}

qint64 GridUndoStack::availableMemory()
{
  // /proc files report size 0, so the file is read in one go (a line loop with atEnd() would stop before the first line)
  QFile f("/proc/meminfo");
  if (f.open(QIODevice::ReadOnly)) {
    QString all = QString::fromLatin1(f.readAll());
    foreach (QString line, all.split('\n')) {
      if (line.startsWith("MemAvailable:")) {
        return line.simplified().section(' ', 1, 1).toLongLong() * 1024;
      }
    }
  }
#ifdef _SC_AVPHYS_PAGES
  long pages = sysconf(_SC_AVPHYS_PAGES);
  long page  = sysconf(_SC_PAGESIZE);
  if (pages > 0 && page > 0) {
    return qint64(pages) * qint64(page);
  }
#endif
  return -1;
}

qint64 GridUndoStack::gridBytes(vtkUnstructuredGrid *grid)
{
  return qint64(grid->GetActualMemorySize()) * 1024;
}

QString GridUndoStack::humanSize(qint64 bytes)
{
  double b = double(bytes);
  if (b >= 1e9) return QString("%1 GB").arg(b/1e9, 0, 'f', 1);
  if (b >= 1e6) return QString("%1 MB").arg(b/1e6, 0, 'f', 0);
  return QString("%1 kB").arg(b/1e3, 0, 'f', 0);
}

qint64 GridUndoStack::ramCap() const
{
  if (m_RamBudget > 0) {
    return m_RamBudget;
  }
  qint64 avail = availableMemory();
  if (avail < 0) {
    return qint64(2048) * 1024 * 1024;
  }
  return avail / 2;
}

qint64 GridUndoStack::ramTotal() const
{
  qint64 total = 0;
  foreach (const Entry &e, m_Undo) if (e.grid) total += e.bytes;
  foreach (const Entry &e, m_Redo) if (e.grid) total += e.bytes;
  return total;
}

qint64 GridUndoStack::diskTotal() const
{
  qint64 total = 0;
  foreach (const Entry &e, m_Undo) if (!e.file.isEmpty()) total += e.bytes;
  foreach (const Entry &e, m_Redo) if (!e.file.isEmpty()) total += e.bytes;
  return total;
}

int GridUndoStack::numRam() const
{
  int n = 0;
  foreach (const Entry &e, m_Undo) if (e.grid) ++n;
  foreach (const Entry &e, m_Redo) if (e.grid) ++n;
  return n;
}

int GridUndoStack::numDisk() const
{
  int n = 0;
  foreach (const Entry &e, m_Undo) if (!e.file.isEmpty()) ++n;
  foreach (const Entry &e, m_Redo) if (!e.file.isEmpty()) ++n;
  return n;
}

GridUndoStack::Entry* GridUndoStack::oldestInRam()
{
  Entry *oldest = NULL;
  for (int i = 0; i < m_Undo.size(); ++i) {
    if (m_Undo[i].grid && (!oldest || m_Undo[i].seq < oldest->seq)) oldest = &m_Undo[i];
  }
  for (int i = 0; i < m_Redo.size(); ++i) {
    if (m_Redo[i].grid && (!oldest || m_Redo[i].seq < oldest->seq)) oldest = &m_Redo[i];
  }
  return oldest;
}

void GridUndoStack::dropOldest()
{
  // both lists are ordered by age, so the oldest snapshot is at the bottom of one of them
  QList<Entry> *list = NULL;
  if (!m_Undo.isEmpty() && (m_Redo.isEmpty() || m_Undo.first().seq < m_Redo.first().seq)) {
    list = &m_Undo;
  } else if (!m_Redo.isEmpty()) {
    list = &m_Redo;
  }
  if (!list) {
    return;
  }
  Entry e = list->takeFirst();
  removeFile(e);
}

bool GridUndoStack::spillOldest()
{
  if (m_DiskBudget <= 0) {
    return false;
  }
  Entry *e = oldestInRam();
  if (!e) {
    return false;
  }
  if (!writeFile(*e, e->grid)) {
    return false;
  }
  e->grid = NULL;
  return true;
}

bool GridUndoStack::makeRoom(qint64 bytes)
{
  qint64 cap = ramCap();
  while (ramTotal() + bytes > cap && numRam() > 0) {
    if (!spillOldest()) {
      // no disk tier (or the write failed): the oldest step of the history goes instead
      dropOldest();
    }
  }
  return ramTotal() + bytes <= cap;
}

bool GridUndoStack::ensureRunDir()
{
  if (!m_RunDir.isEmpty() && QDir(m_RunDir).exists()) {
    return true;
  }
  QString base = m_Directory;
  if (base.isEmpty()) {
    base = QDir::tempPath();
  }
  QDir dir(base);
  if (!dir.exists()) {
    cout << "undo: the disk directory " << qPrintable(base) << " does not exist" << endl;
    return false;
  }
  QString name = QString("engrid-undo-%1").arg(QCoreApplication::applicationPid());
  if (!dir.exists(name) && !dir.mkdir(name)) {
    cout << "undo: cannot create " << qPrintable(dir.absoluteFilePath(name)) << endl;
    return false;
  }
  m_RunDir = dir.absoluteFilePath(name);
  if (!m_FsChecked) {
    m_FsChecked = true;
    QString fs = QString::fromLatin1(QStorageInfo(m_RunDir).fileSystemType());
    if (fs.contains("tmpfs") || fs.contains("ramfs")) {
      cout << "undo: WARNING -- the disk tier " << qPrintable(m_RunDir) << " is on a " << qPrintable(fs)
           << " file system, which lives in RAM; set 'undo: disk directory' to a real disk" << endl;
    }
  }
  return true;
}

bool GridUndoStack::writeFile(Entry &e, vtkUnstructuredGrid *grid)
{
  if (!ensureRunDir()) {
    return false;
  }
  QString file = m_RunDir + QString("/step_%1.vtu").arg(e.seq);
  vtkSmartPointer<vtkXMLUnstructuredGridWriter> writer = vtkSmartPointer<vtkXMLUnstructuredGridWriter>::New();
  writer->SetFileName(qPrintable(file));
  writer->SetInputData(grid);
  writer->SetDataModeToAppended();   // raw binary blocks, no compression: about 1 s per GB
  writer->EncodeAppendedDataOff();
  writer->SetCompressorTypeToNone();
  if (!writer->Write() || writer->GetErrorCode()) {
    QFile::remove(file);
    cout << "undo: writing " << qPrintable(file) << " failed" << endl;
    return false;
  }
  e.file = file;
  return true;
}

bool GridUndoStack::readFile(const Entry &e, vtkUnstructuredGrid *grid)
{
  vtkSmartPointer<vtkXMLUnstructuredGridReader> reader = vtkSmartPointer<vtkXMLUnstructuredGridReader>::New();
  reader->SetFileName(qPrintable(e.file));
  reader->Update();
  if (reader->GetErrorCode() || !reader->GetOutput()) {
    return false;
  }
  grid->DeepCopy(reader->GetOutput());
  return true;
}

void GridUndoStack::removeFile(Entry &e)
{
  if (!e.file.isEmpty()) {
    QFile::remove(e.file);
    e.file = "";
  }
}

GridUndoStack::Tier GridUndoStack::store(QList<Entry> &list, vtkUnstructuredGrid *grid, QString xml, QString label, QString &why)
{
  Entry e;
  e.seq   = ++m_Seq;
  e.label = label;
  e.xml   = xml;
  e.bytes = gridBytes(grid);
  e.grid  = NULL;
  Tier tier = NoTier;
  if (e.bytes <= ramCap() && makeRoom(e.bytes)) {
    e.grid = vtkSmartPointer<vtkUnstructuredGrid>::New();
    e.grid->DeepCopy(grid);
    tier = RamTier;
  } else if (m_DiskBudget > 0) {
    if (e.bytes > m_DiskBudget) {
      why = QString("the grid (%1) is bigger than the disk budget (%2)").arg(humanSize(e.bytes)).arg(humanSize(m_DiskBudget));
      return NoTier;
    }
    if (!writeFile(e, grid)) {
      why = "the snapshot could not be written to " + (m_RunDir.isEmpty() ? m_Directory : m_RunDir);
      return NoTier;
    }
    tier = DiskTier;
  } else {
    why = QString("the grid (%1) does not fit the RAM budget (%2) and there is no disk tier").arg(humanSize(e.bytes)).arg(humanSize(ramCap()));
    return NoTier;
  }
  list.append(e);
  // the disk budget: the oldest steps of the history go, never the snapshot just taken
  while (diskTotal() > m_DiskBudget && numDisk() > 0 && m_Undo.size() + m_Redo.size() > 1) {
    dropOldest();
  }
  return tier;
}

GridUndoStack::Tier GridUndoStack::push(vtkUnstructuredGrid *grid, QString xml, QString label, QString &why)
{
  // a new step forgets the redo history
  for (int i = 0; i < m_Redo.size(); ++i) {
    removeFile(m_Redo[i]);
  }
  m_Redo.clear();
  return store(m_Undo, grid, xml, label, why);
}

void GridUndoStack::discard(int seq)
{
  if (!m_Undo.isEmpty() && m_Undo.last().seq == seq) {
    Entry e = m_Undo.takeLast();
    removeFile(e);
  }
}

bool GridUndoStack::restore(Entry &e, vtkUnstructuredGrid *grid, QString &why)
{
  if (e.grid) {
    grid->DeepCopy(e.grid);
    return true;
  }
  if (!e.file.isEmpty()) {
    if (readFile(e, grid)) {
      return true;
    }
    why = "the snapshot " + e.file + " could not be read";
    return false;
  }
  why = "empty snapshot";
  return false;
}

bool GridUndoStack::undo(vtkUnstructuredGrid *grid, QString current_xml, QString &restored_xml, QString &why)
{
  if (m_Undo.isEmpty()) {
    why = "nothing to undo";
    return false;
  }
  Entry e = m_Undo.takeLast();
  QString why_store;
  if (store(m_Redo, grid, current_xml, e.label, why_store) == NoTier) {
    cout << "undo: the current state cannot be kept for redo (" << qPrintable(why_store) << ")" << endl;
  }
  bool ok = restore(e, grid, why);
  restored_xml = e.xml;
  removeFile(e);
  return ok;
}

bool GridUndoStack::redo(vtkUnstructuredGrid *grid, QString current_xml, QString &restored_xml, QString &why)
{
  if (m_Redo.isEmpty()) {
    why = "nothing to redo";
    return false;
  }
  Entry e = m_Redo.takeLast();
  QString why_store;
  if (store(m_Undo, grid, current_xml, e.label, why_store) == NoTier) {
    cout << "redo: the current state cannot be kept for undo (" << qPrintable(why_store) << ")" << endl;
  }
  bool ok = restore(e, grid, why);
  restored_xml = e.xml;
  removeFile(e);
  return ok;
}

void GridUndoStack::clear()
{
  for (int i = 0; i < m_Undo.size(); ++i) removeFile(m_Undo[i]);
  for (int i = 0; i < m_Redo.size(); ++i) removeFile(m_Redo[i]);
  m_Undo.clear();
  m_Redo.clear();
  if (!m_RunDir.isEmpty()) {
    QDir dir(m_RunDir);
    if (dir.exists() && dir.dirName().startsWith("engrid-undo-")) {
      dir.removeRecursively();
    }
    m_RunDir = "";
  }
}

QString GridUndoStack::summary() const
{
  if (m_Undo.isEmpty() && m_Redo.isEmpty()) {
    return "undo: no steps";
  }
  qint64 ram = ramTotal(), disk = diskTotal();
  QString txt = QString("undo: %1 step%2").arg(m_Undo.size()).arg(m_Undo.size() == 1 ? "" : "s");
  if (!m_Redo.isEmpty()) {
    txt += QString(", redo: %1").arg(m_Redo.size());
  }
  QStringList tiers;
  if (numRam() > 0)  tiers << QString("%1 in RAM %2").arg(numRam()).arg(humanSize(ram));
  if (numDisk() > 0) tiers << QString("%1 on disk %2").arg(numDisk()).arg(humanSize(disk));
  if (!tiers.isEmpty()) {
    txt += " (" + tiers.join(", ") + ")";
  }
  return txt;
}

QList<GridUndoStack::Step> GridUndoStack::steps() const
{
  QList<Step> list;
  for (int i = 0; i < m_Undo.size(); ++i) {
    const Entry &e = m_Undo[i];
    Step s;
    s.seq = e.seq; s.label = e.label; s.bytes = e.bytes;
    s.tier = e.grid ? RamTier : DiskTier;
    s.offset = i - m_Undo.size();
    list.append(s);
  }
  for (int i = m_Redo.size() - 1; i >= 0; --i) {
    const Entry &e = m_Redo[i];
    Step s;
    s.seq = e.seq; s.label = e.label; s.bytes = e.bytes;
    s.tier = e.grid ? RamTier : DiskTier;
    s.offset = m_Redo.size() - i;
    list.append(s);
  }
  return list;
}
