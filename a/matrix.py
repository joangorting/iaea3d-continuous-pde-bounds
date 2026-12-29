from fractions import Fraction as R
import numpy as np, sys


def require(ok):
    if not ok:
        raise ValueError("local-form")


law = sys.argv[1]
require(law in ("4692", "5000"))
n, nz = 3, 4
k, g = R(1021, 1000), R(int(law), 10000)
h, H = R(10, n), R(20, nz)
scale = 2**36


def local(q):
    d1, d2, a, b, s, f = map(
        R,
        ["1.5", ".4", ".03", [".08", ".085", ".13"][q - 1], ".02", ".135"]
        if q < 4
        else ["2", ".3", ".04", ".01" if q == 4 else ".055", ".04", "0"],
    )
    C, E = (f * 2 / 5 + 5 * s / 2) / 2, (f * 2 / 5 - 5 * s / 2) / 2
    d, e, eta = map(R, [".0034", "0", ".001"] if f else [".06", ".0149", ".04"])
    require((k * a + d) * (b + e) >= C * C)
    A = np.full((23, 23), R(0), object)
    I = np.array([[R(int(i == j)) for j in range(23)] for i in range(23)])

    def sq(x):
        return np.outer(x, x)

    def pair(x, y):
        return np.outer(x, y) + np.outer(y, x)

    z = sum(I[14:22]) / 8
    A += k * a * sq(I[0]) + b * sq(I[7]) - C * pair(I[0], I[7]) + E * pair(I[0], z)
    if f:
        A += pair(I[0], I[22]) / 400000
    M = np.array([[R(2, 6), R(1, 6)], [R(1, 6), R(2, 6)]])
    K = np.array([[1, -1], [-1, 1]])
    kron = lambda m: np.kron(m[2], np.kron(m[1], m[0]))
    mass = kron([M] * 3)
    sl = np.s_[14:22, 14:22]
    A[sl] -= (b + E * E / eta) * mass
    A += E * E / eta * sq(z)
    faces = []
    for ax, u in enumerate([h, h, H]):
        A[sl] -= d2 / u**2 * kron([K if j == ax else M for j in range(3)])
        G = []
        T = []
        zm = sum(I[14 + i] * (1 if i >> ax & 1 else -1) for i in range(8)) / 24
        A += 3 * E * E / eta * sq(zm)
        for t, D, loss, reaction in [(0, k * d1, d + eta, k * a), (7, d2, e, b)]:
            l, r = I[t + 1 + 2 * ax : t + 3 + 2 * ax]
            w = D / u**2 - loss / R("9.869")
            require(w > 0)
            A += D / u**2 * sq(r - l) + w * (3 * sq(l + r - 2 * I[t]) + 5 * sq(r - l))
            G.append(30 * w * (l - r) + (3 * E * zm if not t else 0))
            T.append(180 * w + 3 * reaction)
        det = T[0] * T[1] - 9 * C * C
        require(det > 0)
        A -= (T[1] * sq(G[0]) + T[0] * sq(G[1]) + 3 * C * pair(*G)) / det
        for side in range(2):
            j = 1 + 2 * ax + side
            B = g / u * (k * sq(I[j]) + sq(I[j + 7]))
            B[sl] -= (
                g
                / u
                * kron([np.diag([1 - side, side]) if j == ax else M for j in range(3)])
            )
            faces.append(B)
    return [A] + faces


with open(sys.argv[2], "wb") as out:
    import hashlib

    digest = hashlib.sha256(open("SOURCE.md", "rb").read()).hexdigest()
    require(
        digest == "d51684349e1fa0bf3e7945a547bc17b80a407a157fd77e66df440e000aef1d9e"
    )
    out.write(
        f"matrix A 1021 {law} 3 4 {digest} 34272 67968 6084 56052 468 484611 7752 4338 7752 36 81\n".encode()
    )
    for q in range(1, 6):
        for mat in local(q):
            W = mat * (scale * h * h * H)
            require((W == W.T).all())
            L = np.array(
                [[x.numerator // x.denominator for x in row] for row in W], np.int64
            ) - 23 * np.eye(23, dtype=np.int64)
            require(abs(L).max() < 2**52)
            L.tofile(out)
