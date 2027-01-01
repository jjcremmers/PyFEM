"""Mesh a beam of three plies in layers of hexahedra or wedges."""

import argparse
from pathlib import Path

from pyfem.mesher import Model


def build(element: str = "Hex8") -> Model:
    """Return a 40 x 10 x 3 mm beam with a pin hole and thin outer plies."""
    model = Model("LayeredBeam", units="mm")
    beam = model.box(origin=(0, 0, 0), size=(40, 10, 3))
    pin = model.cylinder(origin=(8, 5, -1), axis=(0, 0, 5), radius=2)
    beam = model.subtract(beam, pin)
    lower, rest = model.partition(beam, z=0.5)
    core, upper = model.partition(rest, z=2.5)

    for name, solid, layers in (
        ("Lower", lower, 2),
        ("Core", core, 4),
        ("Upper", upper, 2),
    ):
        model.element_group(name, solid)
        model.mesh.set_layers(layers, solid=solid)
    left = lower.faces.at(x=0) | core.faces.at(x=0) | upper.faces.at(x=0)
    model.node_group("Left", left)
    model.surface_group("Top", upper.faces.at(z=3))
    model.mesh.set_size(1.5)
    model.mesh.refine_curvature(24)
    model.mesh.generate(element, swept=True)
    model.mesh.validate(raise_on_error=True)
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--element", choices=("Hex8", "Wedge6"), default="Hex8")
    parser.add_argument("--output", type=Path, default=Path("."))
    arguments = parser.parse_args()

    beam = build(arguments.element)
    print(beam.export(arguments.output / "beam_dawn.dat", format="dawn"))
    if arguments.element == "Hex8":  # PyFEM cannot load the triangles of wedges
        print(beam.export(arguments.output / "beam_pyfem.dat", format="pyfem"))
    print(beam.export(arguments.output / "beam.vtu"))
