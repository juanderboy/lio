"""Exercise the automatic and manual GPU point limits against the same PBE binary."""
from test_pbe_gradient import WATER, WATER_FD, OXYGEN, OXYGEN_FD, run_case


def check_blocks():
    for name, xyz, spin, reference in [
            ("water", WATER, None, WATER_FD),
            ("oxygen", OXYGEN, 2, OXYGEN_FD)]:
        baseline = run_case(name, xyz, spin, reference, True, 0)
        for limit in (None, "auto", 1024, 4096):
            tiled = run_case(f"{name} {limit}", xyz, spin, reference, True, limit)
            if max(abs(x-y) for x, y in zip(baseline, tiled)) > 1e-5:
                raise AssertionError(f"{name} forces changed with {limit} points")


if __name__ == "__main__":
    check_blocks()
