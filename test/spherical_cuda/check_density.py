"""Compare every active point and sampled spin projections at fixed P."""
import numpy as np


def unpack(data):
    out = np.empty((17, n))
    first = 0
    for a, k, m in tiles:
        assert a == first and k > 0
        first += k
        tile = data[17*a:17*first]
        if not m:
            assert not np.any(tile)
        out[:16, a:first] = tile[:16*k].reshape(4, k, 4).transpose(0, 2, 1).reshape(16, k)
        out[16, a:first] = tile[16*k:]
    assert first == n and np.isfinite(out).all()
    return out


def compare(label, ref, val, limit):
    assert ref.shape == val.shape
    delta = np.abs(ref-val)
    scaled = np.max(delta/(1+np.abs(ref)))
    print(label, "max", delta.max(), "rms", np.sqrt(np.mean(delta**2)), "scaled", scaled)
    assert scaled <= limit, label


n = int(np.fromfile("input.bin", "i4", 1)[0])
with open("grid.bin", "rb") as f:
    nt = int(np.fromfile(f, "i4", 1)[0])
    f.seek(16)
    weights = np.fromfile(f, "f8", n)
    f.seek(16+20*n)
    tiles = []
    for _ in range(nt):
        a, k, m = map(int, np.fromfile(f, "i4", 3))
        tiles.append((a, k, m))
        f.seek(4*m, 1)
    assert not f.read()

cpu = np.fromfile("xc.bin", "f8")
gpu = np.fromfile("gpu.bin", "f8")
assert cpu.size == 17*n and gpu.size == cpu.size+1
a, b = unpack(cpu), unpack(gpu[:-1])
projection = np.fromfile("projected.bin", "f8")
assert projection.size == 6*sum(t[2] for t in tiles)
compare("W", projection, np.fromfile("gpu_projected.bin", "f4"), 3e-6)
for spin in range(2):
    j = 4*spin
    print("spin", spin)
    compare("rho", a[j], b[j], 3e-6)
    compare("grad", a[j+1:j+4], b[j+1:j+4], 3e-6)
    compare("weighted dr", a[j+8], b[j+8], 3e-7)
    compare("weighted dg", a[j+9:j+12], b[j+9:j+12], 3e-7)
    np.testing.assert_allclose(a[j] @ weights, b[j] @ weights, atol=2e-6, rtol=0)
compare("F", a[-1], b[-1], 3e-6)
print("Exc CPU GPU delta", a[-1] @ weights, gpu[-1], gpu[-1]-a[-1] @ weights)
np.testing.assert_allclose(b[-1] @ weights, gpu[-1], atol=1e-10, rtol=0)
np.testing.assert_allclose(a[-1] @ weights, gpu[-1], atol=3e-6, rtol=0)

# CPU writes two full Fortran matrices. The historical CUDA scatter packs
# the upper triangle by row and shares it only for identical input spins.
nao = int(np.fromfile("input.bin", "i4", 2)[1])
p = np.fromfile("density.bin", "f8").reshape(2, nao, nao)
v = np.fromfile("vxc.bin", "f8").reshape(2, nao, nao)
np.testing.assert_array_equal(v, v.transpose(0, 2, 1))
same = np.array_equal(p[0], p[1])
i, j = np.triu_indices(nao)
packed = np.fromfile("gpu_vxc.bin", "f8").reshape(1 if same else 2, len(i))
assert np.isfinite(packed).all() and np.isfinite(v).all()
if same:
    np.testing.assert_array_equal(v[0], v[1])
for spin in range(2):
    ref = v[spin, i, j]
    val = packed[0 if same else spin]
    delta = val-ref
    rms = np.sqrt(np.mean(delta**2))
    worst = np.argmax(abs(delta))
    print("Vxc", spin, "max", abs(delta[worst]), "index", i[worst], j[worst],
          "rms", rms, "trace_delta", np.sum(delta*p[spin, i, j]*np.where(i == j, 1, 2)))
    assert abs(delta[worst]) < 2e-6 and rms < 5e-8
