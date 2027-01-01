# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Joris J.C. Remmers

"""A project with undo and redo."""

from collections.abc import Callable
from copy import deepcopy
from itertools import count
from typing import TypeVar

from pyfem.mesher.core.project import Project

T = TypeVar("T")


class Document:
    """Holds the current project and its earlier states.

    Every state has its own revision number, also after an undo. A mesh is
    therefore current again when the state that it was made from returns.
    """

    def __init__(self, project: Project):
        self.project = project
        self._revisions = count(project.revision + 1)
        self._saved = project.revision
        self._undo: list[tuple[str, Project]] = []
        self._redo: list[tuple[str, Project]] = []

    @property
    def modified(self) -> bool:
        """Whether the project differs from its saved state."""
        return self.project.revision != self._saved

    def mark_saved(self) -> None:
        """Remember the current state as the saved one."""
        self._saved = self.project.revision

    @property
    def undo_label(self) -> str | None:
        """Description of the change that undo would revert."""
        return self._undo[-1][0] if self._undo else None

    @property
    def redo_label(self) -> str | None:
        """Description of the change that redo would repeat."""
        return self._redo[-1][0] if self._redo else None

    def apply(self, label: str, change: Callable[[Project], T]) -> T:
        """Apply a change to the project. If it fails, nothing changes."""
        candidate = deepcopy(self.project)
        result = change(candidate)
        candidate.revision = next(self._revisions)
        self._undo.append((label, self.project))
        self._redo.clear()
        self.project = candidate
        return result

    def undo(self) -> None:
        """Return to the state before the last change."""
        self._step(self._undo, self._redo)

    def redo(self) -> None:
        """Repeat the last change that was undone."""
        self._step(self._redo, self._undo)

    def _step(self, source, destination) -> None:
        if source:
            label, project = source.pop()
            destination.append((label, self.project))
            self.project = project
