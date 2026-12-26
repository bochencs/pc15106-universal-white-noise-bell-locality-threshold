"""Small exact algebra and inequality checks for PC-015106. Standard library only."""

from fractions import Fraction as Q
from itertools import product
from math import factorial


def check_main_constants() -> None:
    # Replace e by 11/4 above and sqrt(2),sqrt(3) by 2 above.
    assert Q(11, 4)**2 < 8
    error = 16 * Q(2, 10**6) + 16 * (Q(1, 10**6) + Q(12, 10**12)) + Q(8 * 2, 10**6)
    assert error < Q(1, 10000)
    assert Q(1, 136) - error > Q(1, 200)
    assert Q(1, 1600) + Q(1, 256) + Q(8 * 2, 10**6) < Q(1, 200)
    assert Q(1, 48) - Q(3, 136) + error < 0
    angular_gap = Q(1, 48) - Q(2, 136) - Q(1, 1600) - Q(1, 256)
    assert 100 * angular_gap > Q(3, 20)
    assert Q(3, 20) - 800 * Q(2, 10**5) > Q(1, 10)
    # Integrate scalar light-coordinate density and its second moment with u=|z|².
    for power in [0, 1]:
        moment = Q(3, 4) * sum(
            coefficient * Q(4**(power + j + 1), power + j + 1)
            for j, coefficient in enumerate([1, -Q(1, 2), Q(1, 16)])
        )
        assert moment == 1
    # Sufficient estimates uniform in L >= 4, using lower terms of exp(t).
    assert Q(42**3, factorial(3)) >= 2
    assert Q(88**3 * 4**2, 8 * factorial(3)) > 2400
    assert 2 * Q(11, 4)**2 < 16
    assert Q(1, 8) + Q(3, 100) < Q(1, 6)
    assert 1 - Q(9, 32) == Q(23, 32)


# Hermitian matrices use real, imaginary components for each entry, in row-major order.
# Complex products below are on Gaussian integers of small magnitude exactly represented
# by binary64. All manipulations of normalized matrices use rational arithmetic.
Matrix = tuple[Q, ...]


def projector(vector: tuple[complex, ...], norm_squared: int) -> Matrix:
    values = []
    for x in vector:
        for y in vector:
            z = x * y.conjugate()
            values.extend([Q(int(z.real), norm_squared), Q(int(z.imag), norm_squared)])
    return tuple(values)


def diagonal(entries: list[Q]) -> Matrix:
    return tuple(
        x if i == j and part == 0 else Q(0)
        for i, x in enumerate(entries)
        for j in range(len(entries))
        for part in range(2)
    )


def trace_product(x: Matrix, y: Matrix) -> Q:
    return sum(a * b for a, b in zip(x, y))


def check_spherical_inverse(d: int) -> None:
    # Independent exact fourth-moment cubature: coordinate rays plus random fourth roots.
    basis = [tuple(int(j == i) for j in range(d)) for i in range(d)]
    design = [(Q(1, d * (d + 1)), projector(x, 1)) for x in basis]
    for phases in product((1, -1, 1j, -1j), repeat=d):
        design.append((Q(d, (d + 1) * 4**d), projector(phases, d)))
    assert sum(w for w, _ in design) == 1
    test = projector((1j, 2 + 1j, -3, 1 - 2j)[:d], 7)
    trace = trace_product(test, diagonal([Q(1)] * d))
    total = [Q(0)] * (2 * d * d)
    for weight, omega in design:
        multiplier = weight * d * ((d + 1) * trace_product(omega, test) - trace)
        for index, entry in enumerate(omega):
            total[index] += multiplier * entry
    assert tuple(total) == test


def frames(phase_shift: int) -> list[tuple[Q, tuple[complex, ...], int]]:
    # A nonorthogonal POVM mixing three bases with a very small outcome weight.
    small = Q(1, 2**28)
    directions = []
    for i in range(4):
        directions.append((small, tuple(int(i == j) for j in range(4)), 1))
        directions.append((Q(1, 3), tuple(1j**((i * j + phase_shift * int(j == 1)) % 4) for j in range(4)), 4))
        directions.append((Q(2, 3) - small, tuple(1j**((i * j + (1 + phase_shift) * int(j == 2)) % 4) for j in range(4)), 4))
    return directions


def check_joint_law(amplitudes: tuple[int, ...], compressed: bool) -> int:
    # This tests the matrix identities (11), (14), (15) and a compressed covariance variant at d=4.
    # It does not apply any of the asymptotic tail estimates to small d.
    d = 4
    rank = len(amplitudes)
    norm = sum(z**2 for z in amplitudes)
    eigenvalues = [Q(z**2, norm) for z in amplitudes]
    length = Q(4)
    if compressed:
        sigma = [1 / (length * (1 + length * z)) for z in eigenvalues]
        moments = [s + Q(1, 2 * rank) for s in sigma]
    else:
        sigma = [1 / (2 * length**2 * z) if z > 1 / length else 1 / length for z in eigenvalues]
        moments = [
            s * (1 + 1 / length) + 1 / (2 * length) if z > 1 / length else Q(3, 2) / length
            for z, s in zip(eigenvalues, sigma)
        ]
    m = diagonal(moments)
    source_marginal = diagonal(eigenvalues)
    identity = diagonal([Q(1)] * rank)
    weighted_coordinates = [
        Q(a * b, norm) for a in amplitudes for b in amplitudes for _ in range(2)
    ]
    weighted_m = tuple(x * w for x, w in zip(m, weighted_coordinates))
    z_mass = length**2 * trace_product(m, weighted_m)
    theta = Q(1, 32)
    white_residual = 1 - theta * z_mass
    p = theta * length**2 / (32**2 * d**2)
    assert z_mass <= 9 and white_residual > 0
    both = []
    for phase in [0, 1]:
        records = []
        matrices = [(weight, vector, scale, projector(vector[:rank], scale)) for weight, vector, scale in frames(phase)]
        weighted_sum = [sum(w * a[j] for w, _, _, a in matrices) for j in range(len(m))]
        assert tuple(weighted_sum) == identity
        # Insert a nonconstant positive truncation defect to check exact cancellation.
        raw = []
        errors = []
        for index, (weight, _, _, matrix) in enumerate(matrices):
            defect = Q(index + 1, 10**10) if not compressed else Q(0)
            errors.append(tuple(defect * x for x in matrix))
            raw.append(tuple(weight * (x + y - z) / (32 * d) for x, y, z in zip(matrix, diagonal(sigma), errors[-1])))
        unused = [x - sum(row[j] for row in raw) for j, x in enumerate(m)]
        average = [sum(matrices[i][0] * e[j] / d for i, e in enumerate(errors)) for j in range(len(m))]
        for index, (weight, vector, scale, matrix) in enumerate(matrices):
            response = tuple(
                x + weight * (y + (z - b) / 32) / d
                for x, y, z, b in zip(raw[index], unused, errors[index], average)
            )
            centered = tuple(x - y / d for x, y in zip(matrix, identity))
            assert response == tuple(weight / d * (x + y / 32) for x, y in zip(m, centered))
            correction = (
                p * d * (trace_product(matrix, source_marginal) - Q(1, d))
                - theta * length**2 / 32 * trace_product(centered, weighted_m)
            )
            assert abs(correction) <= white_residual / 2
            records.append((weight, vector, scale, response, correction))
        assert sum(w * correction for w, _, _, _, correction in records) == 0
        both.append(records)
    total = Q(0)
    for wi, x, nx, left, left_residual in both[0]:
        for wj, y, ny, right, right_residual in both[1]:
            model = theta * length**2 * sum(a * b * c for a, b, c in zip(left, right, weighted_coordinates))
            model += wi * wj / d**2 * (white_residual + left_residual + right_residual)
            amplitude = sum(a.conjugate() * t * b for a, t, b in zip(x, amplitudes, y))
            born = Q(int((amplitude.conjugate() * amplitude).real), norm * nx * ny)
            expected = wi * wj * (p * born + (1 - p) / d**2)
            assert model == expected
            total += model
    assert total == 1
    return len(both[0]) * len(both[1])


if __name__ == "__main__":
    check_main_constants()
    for dimension in range(2, 5):
        check_spherical_inverse(dimension)
    entries = sum(check_joint_law(x, False) for x in [(1, 1, 1, 1), (2, 1, 0, 0), (10000, 4, 2, 1), (1, 0, 0, 0)])
    entries += sum(check_joint_law(x, True) for x in [(1,), (1, 2), (7, 5, 2)])
    print(f"Passed scalar moment and constant checks, 3 exact spherical inversions and {entries} complex POVM joint probabilities.")

