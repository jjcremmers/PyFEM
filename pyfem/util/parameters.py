# SPDX-License-Identifier: MIT
# Copyright (c) 2011-2026 Joris J.C. Remmers

"""Declarations of the input parameters of PyFEM classes.

A class of PyFEM (an element, a material, a solver, an output module, ...)
reads its parameters from its block of the input file. For the GUI it can
declare them in a class attribute ``parameters``, a tuple of
:class:`Parameter`, and give a one-line ``summary``. These lines go at the
end of the class, below a comment that says they are only needed for the
GUI::

    class PlaneStress(BaseMaterial):

        def __init__(self, props):
            ...

        # -- for the GUI ---------------------------------------------------
        # The lines below describe this class for the PyFEM GUI (pyfem.gui)
        # ... a command-line-only version of PyFEM can omit them.

        summary = "Linear elastic, isotropic material in plane stress."

        parameters = (
            Parameter("E", "float", "Young's modulus.", minimum=0.0, open_minimum=True),
            Parameter("nu", "float", "Poisson's ratio.", minimum=-1.0, maximum=0.5,
                      open_minimum=True),
            Parameter("rho", "float", "Mass density.", default=None),
        )

The declaration is part of the class, not of an object, so a program can
read it without creating the object, which for most classes needs a mesh.
The GUI uses it to show a form with a field per parameter; it can also check
an input file and write the parameter tables of the manual.

:func:`parameters_of` collects the parameters of a class and of its base
classes; :func:`summary_of` gives its one-line ``summary``.
"""

from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple


class _Required:
    """The default of a parameter without a default: it must be given."""

    def __repr__(self) -> str:
        return "REQUIRED"


REQUIRED = _Required()

# The kinds of value a parameter can have, as written in an input file.
KINDS = ("float", "int", "bool", "str", "list", "block")


@dataclass(frozen=True)
class Parameter:
    """One parameter of a block of the input file.

    Attributes:
        name: The key in the input file.
        kind: One of :data:`KINDS`.
        description: One line that says what the parameter does.
        default: The value used when the key is missing; :data:`REQUIRED`
            when the key must be given; None when the parameter is not used
            unless it is given.
        default_text: How to show a default that depends on the analysis,
            for example "the name of the input file".
        choices: The values that are allowed, if there is a fixed set.
        minimum, maximum: Bounds of a number; ``open_minimum`` and
            ``open_maximum`` exclude the bound itself.
        unit: The unit, or "" for a number without one.
        fields: For a parameter of kind "block": the keys that the class
            itself reads from that block, on top of the parameters of the
            block's own type. The thermal elements, for example, read
            heatConductivity from their material block. For a parameter of
            kind "list": the keys that the class reads from each block
            named in the list (the material blocks of a laminate).
    """

    name: str
    kind: str
    description: str = ""
    default: Any = REQUIRED
    default_text: str = ""
    choices: Tuple[Any, ...] = ()
    minimum: Optional[float] = None
    maximum: Optional[float] = None
    open_minimum: bool = False
    open_maximum: bool = False
    unit: str = ""
    fields: Tuple["Parameter", ...] = ()

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ValueError(f"parameter {self.name}: kind must be one of {KINDS}")
        if self.fields and self.kind not in ("block", "list"):
            raise ValueError(f"parameter {self.name}: only a block or a list can have fields")

    @property
    def required(self) -> bool:
        return self.default is REQUIRED

    def describe_default(self) -> str:
        """The default as a reader would like to see it."""
        if self.required:
            return "required"
        if self.default_text:
            return self.default_text
        if self.default is None:
            return "not used unless given"
        return format_value(self.default)

    def describe_range(self) -> str:
        """The allowed values of a number, for example "0 < E" or
        "-1 < nu <= 0.5"; empty when there are no bounds."""
        low = "" if self.minimum is None else \
            f"{self.minimum:g} {'<' if self.open_minimum else '<='} "
        high = "" if self.maximum is None else \
            f" {'<' if self.open_maximum else '<='} {self.maximum:g}"
        return f"{low}{self.name}{high}" if low or high else ""

    def check(self, value: Any) -> Optional[str]:
        """A message when ``value`` is not allowed, otherwise None."""
        if self.kind == "block":
            return None
        if self.choices and value not in self.choices:
            return f"{self.name} must be one of {', '.join(map(format_value, self.choices))}"
        if self.kind in ("float", "int"):
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                return f"{self.name} must be a number"
            if self.kind == "int" and int(value) != value:
                return f"{self.name} must be a whole number"
            low, high = self.minimum, self.maximum
            if low is not None and (value < low or (self.open_minimum and value == low)):
                return f"{self.name} must be {'>' if self.open_minimum else '>='} {low:g}"
            if high is not None and (value > high or (self.open_maximum and value == high)):
                return f"{self.name} must be {'<' if self.open_maximum else '<='} {high:g}"
        if self.kind == "bool" and not isinstance(value, bool):
            return f"{self.name} must be true or false"
        if self.kind == "str" and not isinstance(value, str):
            return f"{self.name} must be a text"
        return None


def parameters_of(cls: type) -> List[Parameter]:
    """The parameters of ``cls``: its own first, then those of its base
    classes that it does not declare again."""
    found = {}
    for klass in cls.__mro__:
        for parameter in klass.__dict__.get("parameters", ()):
            found.setdefault(parameter.name, parameter)
    return list(found.values())


def fields_of(cls: Optional[type], block: str,
              values: Optional[Dict[str, Any]] = None) -> List[Parameter]:
    """The keys that ``cls`` itself reads from its nested block ``block``
    (see :attr:`Parameter.fields`); empty when ``cls`` is None or declares
    no such fields. ``values`` are the keys and values of the block of
    ``cls``: with them, a block that is named in a list parameter with
    fields gets the fields of that list."""
    if cls is None:
        return []
    for parameter in parameters_of(cls):
        if parameter.name == block and parameter.kind == "block":
            return list(parameter.fields)
    for parameter in parameters_of(cls):
        if parameter.kind == "list" and parameter.fields and values:
            names = values.get(parameter.name)
            if isinstance(names, (list, tuple)) and block in names:
                return list(parameter.fields)
    return []


def declares_parameters(cls: type) -> bool:
    """Whether ``cls`` or a base class declares its parameters (an empty
    declaration counts: the class has no parameters)."""
    return any("parameters" in klass.__dict__ for klass in cls.__mro__)


def summary_of(cls: type) -> str:
    """The one-line ``summary`` of ``cls``, or the first line of its
    docstring."""
    summary = cls.__dict__.get("summary")
    if summary:
        return summary
    doc = (cls.__doc__ or "").strip()
    return doc.splitlines()[0].strip() if doc else ""


def format_value(value: Any) -> str:
    """``value`` as it is written in an input file."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return f'"{value}"'
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(format_value(v) for v in value) + "]"
    return repr(value) if isinstance(value, float) else str(value)
