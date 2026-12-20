"""Backward-compatible alias for :mod:`SolidLikeShell`."""

from .SolidLikeShell import SolidLikeShell


class SLS(SolidLikeShell):
  """Deprecated compatibility name for :class:`SolidLikeShell`."""

  # -- for the GUI --------------------------------------------------------
  # The lines below describe this class for the PyFEM GUI (pyfem.gui): a
  # one-line summary and the parameters of its block in the input file,
  # with their kinds and defaults (see pyfem.util.parameters). The analysis
  # itself does not use them: a command-line-only version of PyFEM can omit
  # them.

  summary = "Solid-like shell element; the same as SolidLikeShell (older name)."

  # The parameters are those of SolidLikeShell (see parameters_of in
  # pyfem.util.parameters): SLS adds or changes none.

