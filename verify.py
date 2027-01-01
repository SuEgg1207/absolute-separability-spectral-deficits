"""Exact scalar checks for Absolute separability with four spectral deficits.
Printed decimals are for display only. Comparisons use fractions.
"""

if not __debug__:
    raise SystemExit("Run without -O or -OO so all assertions execute.")
from math import isqrt
from fractions import Fraction as F


def row(s):
    return tuple(map(F, s.split()))


def maximum(P, u):
    c = P(F(0))
    a = (P(F(1)) + P(F(-1))) / 2 - c
    b = P(F(1)) - c - a
    m = max(c, P(u))
    if a < 0 and 0 < -b / (2 * a) < u:
        m = max(m, c - b * b / (4 * a))
    return m


T, p = row(".5 2.25")
assert (4 - p * T) ** 2 > 8 + T * T and (p * p - 1) / 2 > 2
assert 4 - 16 * F(".078") ** 2 > F("3.9")
assert F(".354") ** 2 > F("1/8")


def small_pivot(h):
    z = 2 - F("1.267") * h
    return F("1.45") * (h * h / 2 + z * z / (6 * F("1.9"))) + z * z + 4 * h * z


assert (3 - F("1.267")) ** 2 >= 3
assert maximum(small_pivot, 2 / F("1.267")) < p * p
# Section 2. Averaged pivot intervals.
PIVOTS = [
    "0.25 0.265 1.221 1.04 0.346 1 1.1 1",
    "0.265 0.28 1.182 1.008 0.348 1 1.1 1",
    "0.28 0.295 1.149 0.978 0.35 1 1 1",
    "0.295 0.31 1.12 0.95 0.352 1 1 1",
    "0.31 0.33 1.09 0.923 0.353 1 1 1",
    "0.33 0.35 1.065 0.89 0.353 1 1.1 0.9",
    "0.35 0.37 1.046 0.859 0.352 1 1.2 0.7",
    "0.37 0.39 1.031 0.829 0.35 1 1.2 0.7",
    "0.39 0.42 1.015 0.801 0.347 1 1.3 0.6",
    "0.42 0.46 1.003 0.762 0.341 1 1.4 0.4",
    "0.46 0.52 1 0.713 0.328 1 1.3 0.2",
    "0.52 0.6 1 0.645 0.306 1.2 1.2 0",
    "0.6 0.68 1.016 0.562 0.277 1.9 1 0",
]
for l, r, s, D, P, i, j, u in map(row, PIVOTS):
    if s > 1:
        a = r if r <= F(".5") else l
        assert (1 + 1 / (2 * a) - s) ** 2 >= (1 - a) / a and 1 + 1 / (2 * a) > s
    assert ((1 + i) * j) ** 2 * r <= 64 * (1 - r)
    assert (1 + 2 * l) ** 2 * (1 - l) <= 4 * l * (1 + l) ** 2 * D**2 and D >= F(".5")
    for a in (l, r):
        assert P**2 * (1 + a) ** 2 <= a * (1 - a)
    K = (1 + l) / (1 - l)
    B = (1 + j) / 2
    C = (1 + i) / 2
    E = C / 2 * max(0, 1 - 4 * P / (j * C)) ** 2

    def gap(h, second):
        z = 2 - s * h
        J = (
            z * z
            if u == 1
            else u * z * z
            + (1 - u) * K / (K - 1 + u) * (1 - h + D * h) ** 2
            + r * h * h / (4 * (1 + r))
        )
        base = C * (h * h / 2 + z * z * r / (2 * i * (1 - r))) + J
        V = 1 - h + l * z / (1 + l) + F(".354") * h
        R = (1 - l) / (1 + l)
        if second:
            L = (2 * z - V - j * E * h / 2) / R
            bound = B * (base + 4 * h * z / j)
        else:
            L = 2
            bound = B * (base + 2 * h * (V + R * L) / j + E * h * h)
        return bound - F("3.9") - F(".578") * L

    M = max(maximum(lambda h: gap(h, second), 2 / s) for second in (False, True))
    print("A", float(l), float(M))
    assert M < 0
assert 1 + F(1, 2) / F(".25") - F("1.267") > 0
# Dominant pivots and localization.
dcaps = iter(row("4.93 4.98 4.94 4.96"))
for l, r, eta, i, j, H in map(
    row,
    [
        ".68 .75 .434 1.3 1.4 .5",
        ".75 .85 .50 1.3 1 1",
        ".85 .90 .612 2.6 1 1",
        ".90 .91 .683 3.6 1 1",
    ],
):
    assert (1 - eta) ** 2 >= 1 - l
    if H < 1:
        assert ((1 + i) * j * r) ** 2 <= 64 * (1 - r)

    def P(h):
        v = 1 - eta * h
        return (
            (1 + j)
            / 2
            * (
                (1 + i) / 2 * (H * h * h + v * v / (2 * i * r * (1 - r)))
                + (1 + l) / (2 * l) * v * v
                + 4 * h * v / (j * l)
            )
        )

    M = maximum(P, min(F(2), 1 / eta))
    print("D", float(M))
    assert M < next(dcaps) < p * p
a, e, U = row(".91 .70 1.95")
assert (1 - e) ** 2 >= 1 - a and (1 + a) ** 2 * (1 - a) < (2 * a * e) ** 2


def cost(h):
    z = (1 - e * h) / a
    return z * z + 4 * h * z


assert maximum(cost, 1 / e) < U and F("1.5") / e**2 + U < p * p
assert p * p - U > F("1.76") ** 2 and (1 - a) / a < F(".315") ** 2
assert a - 1 / F(12) > 1 / F("1.22")
assert (1 - 1 / F("1.22")) / F(".315") > F(".57") and 1 / F(".22") < F("4.55")
assert 2 * F(".76") * F(".57") > F(".86")
assert (2 + F("4.55") / 8) ** 2 > F("4.55") + U
assert F(".22") < F(".47") ** 2 and F(".22") / F(".53") < F(".47")
assert (F(".64") / F(".47") - 1) ** 2 > F("1/8")
assert (F(".51") / F(".47") - 1) ** 2 > F("1/200")
assert F(".22") * F("1.25") < F(".14") * (F(".78") * F("2.25") + 1)


def negative(P):
    c = P(F(0))
    b = (P(F(1)) - P(F(-1))) / 2
    a = P(F(1)) - c - b
    print("Quadratic", float(a), float(b * b - 4 * a * c))
    assert a < 0 and b * b < 4 * a * c


for d, M, l, r in map(row, [".49 .22 0 .5", ".36 .154 0 1"]):
    for y in (l, r):
        negative(
            lambda x: T
            * T
            * (x * x + (1 - d * x) ** 2 + 4 * x * (1 + y / 2 - (F(".53") + y / 2) * x))
            - (1 - M * (1 - F(".53") * x)) ** 2
        )
s, t2, u = row(".9375 .1875 .25")
assert t2 / (1 - u) == 4 * (1 - s) == t2 + u * u == T * T
print("Boundary example OK")


# Section 9. The signed spectrum.
def det(m):
    s = 1 + (m - 1) ** 2 / 2
    return (
        4 * (5 * m * m - 2) * (9 * s * s - 2 - 4 * m * m)
        - m * m * (16 + 4 * m - 18 * s) ** 2
    )


for l, r in [row(".8 1.5"), row("1.5 2")]:
    coeff = []
    for i, c in enumerate([-146, 216, 96, 16, -330, 216, -36]):
        term = [F(c)]
        for k in range(6):
            a, b = (l, r) if k < i else (1, 1)
            term = [a * v + b * w for v, w in zip(term + [0], [0] + term)]
        coeff = [v + w for v, w in zip(coeff or [0] * 7, term)]
    assert min(coeff) > 0
    for t in map(F, range(7)):
        assert det((l + r * t) / (1 + t)) * (1 + t) ** 6 == sum(
            v * t**i for i, v in enumerate(coeff)
        )
    print("det", list(map(float, coeff)))
caps = iter(row("8.34 5.85 8.79"))
for l, r, eta, G, H in map(
    row, [".60 .72 .367 1.155 .633", ".72 .85 .47 1.094 .530", ".85 .93 .61 1.05 .39"]
):
    assert (
        (1 - eta) ** 2 >= 1 - l
        and G * G >= (1 + l) / (2 * l)
        and H * H >= 1 - l
        and 16 * (1 - r) >= r * r
    )

    def full(h):
        v = 1 - eta * h
        return (
            h * h / 2 + v * v / (2 * r * (1 - r)) + 4 * h * v / l + (G * v + H * h) ** 2
        )

    result = maximum(full, min(F(2), 1 / eta))
    print("Full", float(result))
    assert result < next(caps) < F(3) ** 2
T = F("1/3")
for y in [F(0), F(1)]:
    negative(
        lambda x: T
        * T
        * (
            x * x
            + (1 + F(".06") * x) ** 2
            + 4 * x * (1 + y / 2 - (F(".47") + y / 2) * x)
        )
        - (F(".72") + F(".112") * x - T * F(".53") * (1 - F(".47") * x)) ** 2
    )
print("Signed OK")
a, e, L = row(".93 .735 4.38")
assert (1 + a) / (2 * a) < F("1.02") ** 2 and 1 - a < F(".265") ** 2


def extra(h):
    v = 1 - e * h
    return 4 * h * v / a + (F("1.02") * v + F(".265") * h) ** 2


assert maximum(extra, 1 / e) < 2
assert F("1.5") / e**2 + 2 < 9 and (1 - a) / a < F(".275") ** 2
assert F("1.73") ** 2 < 3 and F("1.88") ** 2 > F("3.5")
assert F("2.46") * (1 - 1 / F("1.28")) > F(".275")
assert F("3.5") + F("2.46") * (4 - 5 / F("1.28")) / F(".275") > 4
print("Signed localization OK")


s, t, q = row(".93 .28 .895")
assert F(".22") / 16 + F(".14") < F(".154")
assert 3 * t * t == F(".2352") < min(4 * s * (1 - s), F(".25"))
assert 1 - 3 * t / 8 == q
assert 3 * (1 - t - q) ** 2 + 5 * (1 - q) ** 2 == F(".147") > q * q / 9
for n, k, t in [(9, 3, F(".28")), (16, 4, F(".24"))]:
    q = 1 - k * t / (n - 1)
    assert k * t * t <= min(4 * s * (1 - s), F(".25"))
    assert k * (1 - t - q) ** 2 + (n - 1 - k) * (1 - q) ** 2 > q * q / 9
    assert (n - 1) * (n - 2 * (s + k * t) + s * s + k * t * t) > (n - s - k * t) ** 2
    if n == 16:
        assert q == F(".936") and k * (1 - t - q) ** 2 + (n - 1 - k) * (
            1 - q
        ) ** 2 == F(".16896")
print("Extended comparison and four-deficit example passed")

# Section 5. Uniform upper bounds.
rows = PIVOTS.copy()


def coeff(P):
    c = P(F(0))
    return (P(F(1)) + P(F(-1))) / 2 - c, (P(F(1)) - P(F(-1))) / 2, c


caps = row("5.24 5.35 5.44 5.55 5.68 5.71 5.64 5.73 5.78 5.79 5.84 5.89 5.87 5.90")
rows[-1:] = [".60 .64 1.016 .562 .277 1.9 1 0", ".64 .68 1.031 .522 .277 1.9 1 0"]
assert len(rows) == len(caps) == 14
for line, cap in zip(rows, caps):
    l, r, s, D, P, i, j, u = row(line)
    if l >= F(".6"):
        assert (1 + 1 / (2 * l) - s) ** 2 >= (1 - l) / l and 1 + 1 / (2 * l) > s
        assert (1 + 2 * l) ** 2 * (1 - l) <= 4 * l * (1 + l) ** 2 * D**2 and D >= F(
            ".5"
        )
        assert ((1 + i) * j) ** 2 * r <= 64 * (1 - r)
    K = (1 + l) / (1 - l)

    def bound(h):
        z = 2 - s * h
        J = (
            u * z * z
            + (1 - u) * K / (K - 1 + u) * (1 - h + D * h) ** 2
            + r * h * h / (4 * (1 + r))
            if u != 1
            else z * z
        )
        return (
            (1 + j)
            / 2
            * (
                (1 + i) / 2 * (h * h / 2 + z * z * r / (2 * i * (1 - r)))
                + J
                + 4 * h * z / j
            )
        )

    a, b, c = coeff(bound)
    candidates = [bound(F(0)), bound(2 / s)]
    if a < 0 and 0 < -b / (2 * a) < 2 / s:
        candidates.append(c - b * b / (4 * a))
    assert max(candidates) < cap
    print("M", float(l), float(max(candidates)))

assert F("1.95") + 4 < 6 and F(".315") < F(".4")
assert (F(".68") * 2 - 1) ** 2 >= F(1, 8)
for y in [0, 1]:
    negative(
        lambda x: F(".45") ** 2
        * (
            x * x
            + (1 - F(".32") * x) ** 2
            + 4 * x * (1 + F(y, 2) - (F(".5") + F(y, 2)) * x)
        )
        - (F(".75") + F(".125") * x) ** 2
    )
s, t = row(".969 .23")
assert t * t * (1 + 1 / (1 - t)) < 4 * (1 - s) < 3 * t * t < F(1, 6)
assert 24 * t * t / 11 > (1 - 3 * t / 11) ** 2 / 9
assert s * s + 3 * t * t > 1 + (s + 3 * t - 1) ** 2 / 11
print(
    "Unrestricted count OK. Strict example coefficient",
    1 - s - t * t * (1 + 1 / (1 - t)) / 4,
)

s, t = row(".962 .25")
assert F(".45") ** 2 * 6 < F("1.25") ** 2
assert t * t * (1 + 1 / (1 - t)) < 4 * (1 - s) < 3 * t * t
assert F(1, 6) < 3 * t * t < min(F(".45") ** 2, (1 + 5 * (1 - s) / 2) ** 2 / 6)
print("Second strict example passed")

for l, r, s, D, P, i, j, u in map(
    row,
    [
        "0.25 0.265 1.221 1.04 0.346 1 1.1 1",
        "0.265 0.28 1.182 1.008 0.348 1 1.1 1",
        "0.28 0.295 1.149 0.978 0.35 1 1 1",
        "0.295 0.31 1.12 0.95 0.352 1 1 1",
        "0.31 0.32 1.104 0.923 0.353 1 1 1",
        "0.32 0.33 1.09 0.907 0.353 1 1 1",
        "0.33 0.34 1.077 0.89 0.353 1 1.1 0.9",
        "0.34 0.35 1.065 0.875 0.353 1 1.1 0.9",
        "0.35 0.37 1.046 0.859 0.352 1 1.2 0.7",
        "0.37 0.39 1.031 0.829 0.35 1 1.2 0.7",
        "0.39 0.42 1.015 0.801 0.347 1 1.3 0.6",
        "0.42 0.46 1.003 0.762 0.341 1 1.4 0.4",
        "0.46 0.52 1 0.713 0.328 1 1.3 0.2",
        "0.52 0.6 1 0.645 0.306 1.2 1.2 0",
        "0.6 0.68 1.016 0.562 0.277 1.9 1 0",
    ],
):
    if s > 1:
        a = r if r <= F(".5") else l
        assert (1 + 1 / (2 * a) - s) ** 2 >= (1 - a) / a and 1 + 1 / (2 * a) > s
    assert ((1 + i) * j) ** 2 * r <= 64 * (1 - r)
    assert (1 + 2 * l) ** 2 * (1 - l) <= 4 * l * (1 + l) ** 2 * D**2 and D >= F(".5")
    for a in (l, r):
        assert P**2 * (1 + a) ** 2 <= a * (1 - a)
    K = (1 + l) / (1 - l)
    B = (1 + j) / 2
    C = (1 + i) / 2
    E = C / 2 * max(0, 1 - 4 * P / (j * C)) ** 2

    def gap(h, second):
        z = 2 - s * h
        J = (
            z * z
            if u == 1
            else u * z * z
            + (1 - u) * K / (K - 1 + u) * (1 - h + D * h) ** 2
            + r * h * h / (4 * (1 + r))
        )
        base = C * (h * h / 2 + z * z * r / (2 * i * (1 - r))) + J
        V = 1 - h + l * z / (1 + l) + F(".354") * h
        R = (1 - l) / (1 + l)
        if second:
            L = (2 * z - V - j * E * h / 2) / R
            bound = B * (base + 4 * h * z / j)
        else:
            L = 2
            bound = B * (base + 2 * h * (V + R * L) / j + E * h * h)
        return bound - F("4.18") - F(".46") * L

    M = max(maximum(lambda h: gap(h, second), 2 / s) for second in (False, True))
    print("A", float(l), float(M))
    assert M < -F(".001")


# Section 6. Local comparison.
def sqrtup(x):
    return F(1 + isqrt(int(x * 10**10)), 10**5)


def high(f, l, r):
    return maximum(lambda x: f(x + l), r - l)


def cell(l, r, swap):
    b = F(".52") / (1 + l)
    c = F(".52") * r / (1 + r)
    if swap:
        b, c = c, b
    w = max(
        sqrtup(
            F(".27")
            * ((F("1.71") + t * t) if swap else (1 + F("1.71") * t * t))
            / (1 + t) ** 2
        )
        for t in (l, r)
    )
    M = b * b / (F(".73") + b * b)
    N = F(".27") * r / (1 + r) ** 2 * (F(".5") / F(".73") + F(".25"))
    a = 1 - F(".27") / (1 - c)
    assert M + N < 1 and 0 < w < 1

    def excess(x, side, term):
        Q = (
            x * x
            + (1 - (1 - w) * x) ** 2
            + 4 * x * (1 - F(".48") * x)
            + 2 * x * (l if side else r) * (1 - x)
        )
        if side:
            Q -= (x - 1) ** 2 / F(".54")
        return Q - 4 * (1 - term * M * (1 - a * x) - N * (1 - F(".48") * x)) ** 2

    return max(
        high(lambda x: excess(x, u, v), lo, hi)
        for u, lo, hi in [(0, F(0), F(1)), (1, F(1), 1 / F(".48"))]
        for v in (0, 1)
    )


worst = max(cell(F(i, 16), F(i + 1, 16), j) for i in range(16) for j in (0, 1))
print("local max excess", float(worst))
assert worst < -F(".01")
L = F(100, 27)
assert 2 * F(".76") * 27 > 127 * F(".315")
for t in [2, L]:
    assert F("1.95") + (1 + t / 4) ** 2 < F("4.18") + F(".46") * t
s, t = row(".952 .28")
assert 4 * (1 - s) > t * t * (1 + 1 / (1 - t))
assert 4 * (1 - s) < 3 * t * t < F(1, 4)
assert (2 * (1 - s) - 3 * t * t * F(".46")) ** 2 < 4 * (1 - s) ** 2 * (
    1 - 3 * t * t * F("4.18")
)
print("Third strict example and affine bound OK")
assert 12 * F(".29") ** 2 > 1
assert (1 + 1 / F(".71")) / 12 < 4 * F(".051") < F(1, 4)
assert F(5, 4) > (1 + 2 * F(".051")) ** 2
print("Endpoint outside the criterion verified")


# Section 7. Directed square-root bounds and pivot checks.
def low(x):
    return F(isqrt(int(10**12 * x)), 10**6)


def up(x):
    return low(x) + F(1, 10**6)


def check(l, r, u, pos=False):
    m = up((1 - l) / l)
    s = (
        min(1 + 1 / (2 * x) - up((1 - x) / x) for x in [l, r])
        if not l <= F(".5") <= r
        else F(1)
    )
    D = max(F(".5"), (1 + 2 * l) * m / (2 * (1 + l)))
    K = (1 + l) / (1 - l)
    R = (1 - l) / (1 + l)
    P = min(low(a * (1 - a)) / (1 + a) for a in [l, r])

    def excess(h, side):
        z = 2 - s * h
        J = (
            u * z * z
            + (1 - u) * K / (K - 1 + u) * (1 - h + D * h) ** 2
            + r * h * h / (4 * (1 + r))
        )
        i = 2 if pos else 1
        I = F(1 + i, 2)
        A = I * (h * h / 2 + z * z * r / (2 * i * (1 - r))) + J
        V = 1 - h + l * z / (1 + l) + F(".354") * h
        E = I * max(0, 1 - 4 * P / I) ** 2 / 2
        L = (2 * z - V - E * h / 2) / R if side else F("1.88")
        if pos:
            return A + 2 * h * (V + R * L) + E * h * h - F("3.96") - F(".44") * L
        return (
            A
            + 2 * h * (V + R * L)
            + E * h * h
            + F(".16") * m * h
            - F("4.447296")
            - F(".472") * L
        )

    assert (3 if pos else 2) <= 8 * low((1 - r) / r)
    assert s >= 1 - F("0.000001") and 2 < 2 * F("1.88")
    assert D >= F(".5") or 1 - 2 * (1 - D) / s >= 0
    return max(maximum(lambda h: excess(h, j), 2 / s) for j in [0, 1])


def dom(l, r, i, j):
    H = F(".5") * (1 + max(0, 1 - 8 * low(1 - r) / (r * j * (1 + i))) ** 2)
    eta = 1 - up(1 - l)

    def bound(h):
        v = 1 - eta * h
        return (
            (1 + j)
            / 2
            * (
                (1 + i) / 2 * (H * h * h + v * v / (2 * i * r * (1 - r)))
                + (1 + l) / (2 * l) * v * v
                + 4 * h * v / (j * l)
            )
        )

    return maximum(bound, 1 / eta)


for lo, hi, j in [
    (200, 330, 10),
    (330, 355, 9),
    (355, 375, 8),
    (375, 395, 7),
    (395, 425, 6),
    (425, 455, 5),
    (455, 500, 3),
    (500, 550, 1),
    (550, 640, 0),
]:
    val = max((check(F(i, 1000), F(i + 1, 1000), F(j, 10)), i) for i in range(lo, hi))
    assert val[0] < -F(".01")
    print(lo, float(val[0]), val[1])
for lo, hi, i, j in [
    (700, 750, 6, 7),
    (750, 810, 8, 6),
    (810, 870, 13, 5),
    (870, 900, 18, 5),
    (900, 910, 21, 5),
]:
    val = max(
        (dom(F(k, 1000), F(k + 1, 1000), F(i, 4), F(j, 5)), k) for k in range(lo, hi)
    )
    print(lo, float(val[0]), val[1])
    assert val[0] < F("4.78")
for i in range(64, 70):
    assert check(F(i, 100), F(i + 1, 100), F(0), True) < -F(".05")
assert maximum(
    lambda h: h * h / 2 + F(9, 8) * (2 - F(3, 2) * h) ** 2 + 4 * h * (2 - F(3, 2) * h),
    F(4, 3),
) == F(88, 19)
assert maximum(
    lambda h: F(191, 182) * (1 - F(".70") * h) ** 2
    + 4 * h * (1 - F(".70") * h) / F(".91"),
    F(10, 7),
) < F("1.885")
assert F("1.885") + F("1.70") ** 2 < F("4.78")
assert F(".09") / F(".91") < F(".315") ** 2
assert 4 * (1 + F(100, 27) / 20) ** 2 > F("1.885") + F("1.75") ** 2
assert 2 * F(".75") * 27 > 127 * F(".315")
assert F(".577") ** 2 < F(1, 3)
assert F(".578") / 2 < F(".29")
assert F("1.88") > 1
assert 4 * (1 + F("1.88") / 20) ** 2 > F("4.78")
for L in [F("1.88"), F(100, 27)]:
    assert 4 * (1 + L / 20) ** 2 > F("1.885") + (1 + L / 4) ** 2
    print(
        "dominant slack", float(4 * (1 + L / 20) ** 2 - F("1.885") - (1 + L / 4) ** 2)
    )
assert F("4.72") * F("2.2768") - F("2.36") ** 2 - 16 * F(".16") ** 2 - F(".32") == F(
    "4.447296"
)


def phi(r):
    return (1 - r * r) * (2 - r / 2) / (8 * (1 - r / 2))


for r, gain in [(F(".2"), F(".04")), (F(".25"), F(0))]:
    assert phi(r) > F(".1")
    assert (
        F("1.88") * (phi(r) - F(".1"))
        + F(".16") * (low(1 - 2 * r * r) + 2 * r - F("1.73"))
        + gain
        > 0
    )
assert (1 + 1 / F(".71") + F(".29") / F(".71") ** 2) * 5 / 8 < 2
assert F(".48") * (1 + F(".25") ** 2) / 2 > F(".25")
assert F("1.73") ** 2 < 3 and F(1, 3) < F(".578") ** 2
assert (1 - F(1, 3)) * (2 - F(".578") / 2) / (8 * (1 - F(".577") / 2)) > F(".1")
assert 4 * (1 + F("1.88") / 20) ** 2 > F("4.78") > 1 + 2 * F("1.88")

print("Four deficits on 3 x n: all additional scalar checks passed.")
print("All scalar checks passed.")
