# SolidLikeShell

`SolidLikeShell` is the solid-like shell element for thin layered and
laminated structures: a 3D element with 8 or 16 nodes on the bottom and top
surface of the shell, the translational degrees of freedom `u`, `v` and `w`
per node, and internal stretch parameters that are condensed at element
level.

```{warning}
This page was generated with the assistance of AI and must be checked
carefully against the implementation and the conventions of the element being
used.
```

`SolidLikeShell` and `SLS` are the same implementation. The class `SLS` in
`pyfem/elements/SLS.py` is derived from `SolidLikeShell` without changes, so
both type names can be used in the input file:

```text
type = "SolidLikeShell";
type = "SLS";
```

The theory, the input parameters, the restrictions of the current code and
the examples are described on the page [SLS](sls.md). All examples in
`examples/` and `exercises/` use the name `"SLS"`.

## Developer notes

The implementation is the class
{py:class}`pyfem.elements.SolidLikeShell.SolidLikeShell` in
`pyfem/elements/SolidLikeShell.py`; the helper modules are described in the
[developer notes of the SLS page](#sls-developer-notes).

## See also

- [SLS](sls.md): theory, parameters and examples of this element.
- [Elements overview](overview.md).

### Textbook

- Section 10.3, pp. 356–357: solid-like shell elements.
