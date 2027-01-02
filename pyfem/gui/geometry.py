# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""The Geometry page of the PyFEM GUI: make solids and mesh them.

The page shows the window of :mod:`pyfem.mesher`. That is only imported when
the page is opened for the first time, because Gmsh and VTK take time to load
and are optional; without them, the page explains how to install them.

:func:`write_mesh` writes a mesh as the mesh file of a model.
"""

import os
from pathlib import Path
from typing import List, Optional, Tuple

from PySide6.QtCore import QEvent, QSize, Qt
from PySide6.QtGui import QSurfaceFormat
from PySide6.QtWidgets import QLabel, QToolBar, QVBoxLayout, QWidget

from pyfem.gui.mesh import keep_node_tables
from pyfem.gui.style import icon

INSTALL_HELP = """
<h3>The Geometry page needs more packages</h3>
<p>It makes 3D solids and meshes them with Gmsh, and needs Python 3.10 or newer.
Install the packages in the Python environment of PyFEM, from the folder of
PyFEM:</p>
<pre>python -m pip install ".[gui]"</pre>
<p>Then start the GUI again.</p>
<p>Python reported: {error}</p>
"""


def prepare_graphics() -> None:
    """Choose an OpenGL format that VTK can draw in. Qt only uses it for
    windows that are made later, so call this before the first window."""
    surface = QSurfaceFormat()
    surface.setRenderableType(QSurfaceFormat.RenderableType.OpenGL)
    surface.setProfile(QSurfaceFormat.OpenGLContextProfile.CoreProfile)
    surface.setVersion(3, 2)
    surface.setRedBufferSize(8)
    surface.setGreenBufferSize(8)
    surface.setBlueBufferSize(8)
    surface.setAlphaBufferSize(8)
    surface.setDepthBufferSize(24)
    surface.setStencilBufferSize(8)
    QSurfaceFormat.setDefaultFormat(surface)


def _make_editor(page: "GeometryPage"):
    """The window of the mesher, as a widget inside ``page``."""
    from pyfem.mesher.gui.main_window import MainWindow

    class Editor(MainWindow):
        def changeEvent(self, event):  # Qt: the title or "modified" changed
            super().changeEvent(event)
            if event.type() in (QEvent.Type.ModifiedChange, QEvent.Type.WindowTitleChange):
                page.update_title(self)

    options = {} if page.viewport is None else {"viewport": page.viewport}
    editor = Editor(**options)
    editor.setParent(page, Qt.WindowType.Widget)
    for action, name in ((editor.save_action, "save"), (editor.undo_action, "undo"),
                         (editor.redo_action, "redo"), (editor.generate_action, "run"),
                         (editor.cancel_action, "stop")):
        action.setIcon(icon(name))
    for toolbar in editor.findChildren(QToolBar):
        toolbar.setIconSize(QSize(16, 16))
        toolbar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        # Well-known icons need no text, which leaves room for the other tools.
        for action in (editor.save_action, editor.undo_action, editor.redo_action):
            button = toolbar.widgetForAction(action)
            if button is not None:
                button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)
    return editor


class GeometryPage(QWidget):
    """Holds the window of the mesher once :meth:`open_editor` has made it.

    ``viewport`` replaces its 3D view, for tests without a screen.
    """

    def __init__(self, parent=None, viewport=None):
        super().__init__(parent)
        self.viewport = viewport
        self.editor = None
        self.title = QLabel("Geometry")
        self.title.setObjectName("workspaceHeader")
        self.message = QLabel()
        self.message.setWordWrap(True)
        self.message.setTextFormat(Qt.TextFormat.RichText)
        self.message.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.message.setAlignment(Qt.AlignmentFlag.AlignTop)
        self.message.setMargin(20)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.title)
        layout.addWidget(self.message, 1)

    def open_editor(self) -> bool:
        """Make the editor if there is none yet. Returns whether there is one."""
        if self.editor is not None:
            return True
        try:
            editor = _make_editor(self)
        except (ImportError, OSError) as exc:  # OSError: a library of Gmsh is missing
            error = str(exc).replace("&", "&amp;").replace("<", "&lt;")
            self.message.setText(INSTALL_HELP.format(error=error))
            return False
        self.editor = editor
        self.message.hide()
        self.layout().addWidget(editor, 1)
        editor.show()
        self.update_title(editor)
        return True

    def update_title(self, editor) -> None:
        mark = "*" if editor.isWindowModified() else ""
        self.title.setText(f"Geometry: {editor.project.name}{mark}")

    def close_editor(self) -> bool:
        """Close the editor, which stops its processes. Returns False when the
        user cancelled because of unsaved changes."""
        if self.editor is not None:
            if not self.editor.close():
                return False
            self.editor = None
        return True


def write_mesh(mesh, path) -> Tuple[object, List[str], Optional[Path]]:
    """Write a mesh of the Geometry page to the PyFEM mesh file ``path``.

    The loads and boundary conditions of an existing file stay when they refer
    to node groups of the new mesh. Others, such as those on node numbers, no
    longer have a meaning: they are left out and the old file is kept as
    ``<path>.bak``.

    Returns the summary of the export, the entries that were left out, and the
    copy of the old file, if one was made.
    """
    from pyfem.mesher.io.export import export

    path = Path(path)
    old = path.read_text(encoding="utf-8", errors="replace") if path.is_file() else ""
    tables, dropped = keep_node_tables(old, set(mesh.node_groups))
    temporary = path.with_name(f".{path.name}.{os.getpid()}.new")
    backup = None
    try:
        summary = export(temporary, mesh, "pyfem")
        if tables:
            with open(temporary, "a", encoding="utf-8", newline="\n") as file:
                file.write("\n" + tables)
        if dropped:
            backup = _free_name(path)
            backup.write_bytes(path.read_bytes())
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
    return summary, dropped, backup


def _free_name(path: Path) -> Path:
    """A name for a copy of ``path`` that does not replace another file."""
    number = 1
    backup = path.with_name(path.name + ".bak")
    while backup.exists():
        number += 1
        backup = path.with_name(f"{path.name}.bak{number}")
    return backup
