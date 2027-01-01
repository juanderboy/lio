#!/usr/bin/env python3
import sys

sys.path.insert(0,"../../tests_engine")
import energy
import fukui
import mulliken
import forces
import dipole

failed = False
failed |= bool(energy.Check())
failed |= bool(fukui.Check())
failed |= bool(mulliken.Check())
failed |= bool(forces.Check())
# Cartesian CPU double baseline from af0751ac, with the original tolerance.
reference = "dipole_moment.cpu_double.ok" if "--cpu-double" in sys.argv else None
failed |= bool(dipole.Check(reference=reference))

sys.exit(1 if failed else 0)
