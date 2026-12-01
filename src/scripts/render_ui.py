#!/usr/bin/env python3
"""Render a Qt Designer .ui file to a PNG without a display: for judging a dialog layout from a picture.

  render_ui.py FILE.ui OUT.png [--tab N] [--size WxH] [--sample]

--tab N    select tab N (0-based) of the first QTabWidget
--size     window size (default: the dialog's own)
--sample   put a few sample entries into every QListWidget (checkable) so the lists do not look empty
"""
import os, sys
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PyQt5 import uic
from PyQt5.QtWidgets import QApplication, QTabWidget, QListWidget, QListWidgetItem
from PyQt5.QtCore import Qt

args = sys.argv[1:]
if len(args) < 2:
    print(__doc__); sys.exit(1)
ui_file, out = args[0], args[1]
tab = None; size = None; sample = False
i = 2
while i < len(args):
    if args[i] == "--tab": tab = int(args[i+1]); i += 2
    elif args[i] == "--size": size = tuple(int(x) for x in args[i+1].lower().split("x")); i += 2
    elif args[i] == "--sample": sample = True; i += 1
    else: print("unknown option", args[i]); sys.exit(1)
app = QApplication([])
w = uic.loadUi(ui_file)
if sample:
    for lw in w.findChildren(QListWidget):
        for name in ("1 wing", "2 fuselage", "3 farfield", "4 symmetry"):
            it = QListWidgetItem(name); it.setFlags(it.flags() | Qt.ItemIsUserCheckable); it.setCheckState(Qt.Checked if name[0] in "12" else Qt.Unchecked); lw.addItem(it)
if tab is not None:
    tws = w.findChildren(QTabWidget)
    if tws: tws[0].setCurrentIndex(tab)
if size: w.resize(*size)
w.show(); app.processEvents()
w.grab().save(out)
print("written", out, w.width(), "x", w.height())
