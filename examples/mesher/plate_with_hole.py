"""Mesh a plate with a through-hole and export it to Dawn and PyFEM."""

import argparse
from pathlib import Path

from pyfem.mesher import Model


def build(radius: float = 10.0, size: float = 5.0, bore_size: float = 1.0) -> Model:
    """Return a meshed 100 x 50 x 10 mm plate with a central hole."""
    model = Model("PlateWithHole", units="mm")
    plate = model.box(origin=(0, 0, 0), size=(100, 50, 10))
    tool = model.cylinder(origin=(50, 25, -1), axis=(0, 0, 12), radius=radius)
    solid = model.subtract(plate, tool)

    model.element_group("Solid", solid)
    model.node_group("Left", solid.faces.at(x=0))
    model.node_group("Right", solid.faces.at(x=100))
    bore = solid.faces.cylindrical(axis=(0, 0, 1), radius=radius)
    model.mesh.set_size(size)
    model.mesh.refine(bore, size=bore_size, distance=10.0)
    model.mesh.generate(element="Tet4")
    model.mesh.validate(raise_on_error=True)
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius", type=float, default=10.0)
    parser.add_argument("--output", type=Path, default=Path("."))
    arguments = parser.parse_args()

    plate = build(arguments.radius)
    print(plate.export(arguments.output / "plate_dawn.dat", format="dawn"))
    print(plate.export(arguments.output / "plate_pyfem.dat", format="pyfem"))
    print(plate.export(arguments.output / "plate.vtu"))
