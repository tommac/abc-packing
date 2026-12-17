"""Exact numerical certificate for the cross-polytope and abc bounds.

Run with Python 3.9 or later. Only the standard library is needed.
Coefficients of polynomials are stored in increasing order of degree.
"""

from fractions import Fraction as Q
from math import comb, factorial, lcm


PARAMETERS = (13982, 2644, 1047, 548, 333, 222, 158, 117, 90, 71)
DENOMINATOR = 100000
MOMENTS = 12


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def multiply(left, right):
    product = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            product[i + j] += a * b
    return product


def legendre_derivative(j):
    shifted = [(-1) ** (j - k) * comb(j, k) * comb(j + k, k)
               for k in range(j + 1)]
    derivative = [k * shifted[k] for k in range(1, j + 1)]
    weighted = multiply([0, 1, -1], derivative)
    require([(k + 1) * a for k, a in enumerate(weighted[1:])]
            == [-j * (j + 1) * a for a in shifted], "Legendre equation")
    return [Q(a, j * (j + 1)) for a in derivative]


def profile(j):
    if j == 1:
        return {1: Q(1), 3: Q(-1, 29)}
    if j == 3:
        return {3: Q(1), 1: Q(3, 203)}
    return {j: Q(1)}


def squared_profile(j):
    """Return the coefficients of B_j^2/(u(1-u)) after normalization."""
    coefficients = profile(j)
    derivative = [Q(0)] * max(coefficients)
    norm = Q(0)
    for i, weight in coefficients.items():
        norm += weight**2 / (2*i+1)
        for k, c in enumerate(legendre_derivative(i)):
            derivative[k] += weight * c
    for k in range(1, j):
        require(sum(weight * profile(k).get(i, 0) / (2*i+1)
                    for i, weight in coefficients.items()) == 0, "orthogonality")
    square = multiply(derivative, derivative)
    return [a / norm for a in multiply([0, 1, -1], square)]


def log_upper(x):
    """An upper bound for log x when x >= 1, by range reduction."""
    require(x >= 1, "logarithm domain")
    if x > 2:
        return log_upper(x / 2) + log_upper(Q(2))
    t = (x - 1) / (x + 1)
    terms = 16
    partial = sum(2 * t ** (2 * k + 1) / (2 * k + 1) for k in range(terms))
    return partial + 2 * t ** (2 * terms + 1) / ((2 * terms + 1) * (1 - t * t))


def log_lower(x):
    """For 1 <= x <= 4096 the total truncation error is below 10^-14."""
    require(1 <= x <= 4096, "lower logarithm domain")
    remainder = Q(2, 3**33) / (33 * (1 - Q(1, 9)))
    return log_upper(x) - 13 * remainder


def integral_lower(poly):
    """Integrate the first MOMENTS terms of the positive log series."""
    scale = lcm(*(c.denominator for c in poly))
    weights = [int(scale * c) for c in poly]
    power = [1]
    result = Q(0)
    for k in range(1, MOMENTS + 1):
        power = multiply(power, weights)
        moment = sum(Q(a, i + 1) for i, a in enumerate(power)) / scale ** k
        require(0 < moment < 1, "moment range")
        result += moment / k
    return result


def check_entropy_rate():
    """Certify the comparison at the limiting root without floating point."""
    # Alternating sums through an even index bound these quantities above.
    x = Q(2029, 1000)
    sin_hi = sum((-1)**j * x**(2*j+1) / factorial(2*j+1)
                 for j in range(9))
    cos_hi = sum((-1)**j * x**(2*j) / factorial(2*j)
                 for j in range(9))
    require(sin_hi + x*cos_hi < 0, "root < 2.029")
    # Machin's identity for pi. Use a lower sum at 1/5, an upper at 1/239.
    atan = lambda y, n: sum((-1)**j * y**(2*j+1) / (2*j+1)
                             for j in range(n))
    pi_lo = Q(314159, 100000)
    require(16*atan(Q(1,5), 6) - 4*atan(Q(1,239), 3) > pi_lo, "pi")
    a_lo = Q(16968, 10000)
    require(Q(67873, 10000) > 4*a_lo, "scale lower bound")
    require((4*pi_lo*a_lo)**4 * (1+x*x) > (Q(158,10)*x)**4,
            "limiting support rate")
    print("Certified: limiting prime-set rate at zero excess > 15.8")


def check_modern_comparison():
    a, b, s = Q(8, 100), Q(33, 10000), Q(4873, 10000)
    require(4 * (a-b)**2 * (1+a+b)**2 > s*s * (1+2*a)**2 * a * (1+a),
            "Gaussian one-row eigenvalue")
    pi_lo, pi_hi = Q(314159, 100000), Q(314160, 100000)
    atan = lambda y, n: sum((-1)**j * y**(2*j+1) / (2*j+1)
                             for j in range(n))
    require(16*atan(Q(1,5), 7) - 4*atan(Q(1,239), 2) < pi_hi, "upper pi")
    upper_a = log_upper(1+a) + a * log_upper(1 + 1/a)
    lower_b = log_lower(1+b) + b * log_lower(1 + 1/b)
    intercept = upper_a - lower_b + (log_upper(pi_hi*(1-s))-1)/2
    slope = -log_lower(pi_lo/(2*(1-s))) + s/(1-s)
    require(intercept < Q(135, 100000) and slope < -Q(169, 1000),
            "Euclidean comparison")
    require(Q(135, 100000) < min(Q(169, 100000), (Q(169,1000)+Q(48,300))/198),
            "comparison interval")
    print("Certified: Gaussian comparison constants for 1 <= p <= 1.98")


def main():
    poly = [Q(0)] * (2 * len(PARAMETERS) + 1)
    previous = Q(1)
    rate = Q(0)
    for j, numerator in enumerate(PARAMETERS, 1):
        x = Q(numerator, DENOMINATOR)
        rho = x * x / (1 - x * x)
        s = 2 * x / (1 + x * x)
        require(0 < s < previous, "threshold order")
        require(s * s == 4 * rho * (1 + rho) / (1 + 2 * rho) ** 2, "threshold")
        previous = s
        for i, c in enumerate(squared_profile(j)):
            poly[i] += s * c
        rate += log_upper(1 / (1 - x * x)) + 2 * rho * log_upper(1 / x)

    entropy_gain = integral_lower(poly)
    require(entropy_gain > Q(163238518, 10**9), "integral bound")
    require(rate < Q(105712485, 10**9), "rate bound")
    gain = entropy_gain - rate
    threshold = Q(57526, 10**6)
    require(gain > threshold, "entropy gain")
    exp_lower = sum((1 + threshold) ** k / factorial(k) for k in range(16))
    require(2 / exp_lower < Q(69463, 100000), "cross-polytope base")
    require(16 * exp_lower > Q(67873, 10000) ** 2, "abc constant")
    print("Bounds from integer and rational arithmetic")
    print("Integral lower bound, rounded down:", int(entropy_gain * 10**9), "/ 10^9")
    print("Rate upper bound, rounded up:", 1 + int(rate * 10**9), "/ 10^9")
    print("Gain lower bound, rounded down:", int(gain * 10**9), "/ 10^9")
    print("Certified: packing base < 0.69463 and abc threshold > 6.7873")
    check_entropy_rate()

    # Substitute the one-row spherical certificate in just the first mode.
    a, b = Q(20648, 10**6), Q(343, 10**6)
    x = Q(PARAMETERS[0], DENOMINATOR)
    s = 2 * x / (1 + x * x)
    require(4 * (a-b)**2 * (1+a+b)**2 > s*s * (1+2*a)**2 * a * (1+a),
            "one-row eigenvalue")
    first = log_lower(1 / (1 - x*x)) + 2 * x*x / (1 - x*x) * log_lower(1 / x)
    upper_a = log_upper(1+a) + a * log_upper(1 + 1/a)
    lower_b = log_lower(1+b) + b * log_lower(1 + 1/b)
    require(first - upper_a + lower_b > Q(3035, 10**7), "one-row saving")
    improved = Q(57829, 10**6)
    require(gain + first - upper_a + lower_b > improved, "improved gain")
    exp_lower = sum((1 + improved) ** k / factorial(k) for k in range(16))
    require(2 / exp_lower < Q(69442, 100000), "improved packing base")
    require(16 * exp_lower > Q(67883, 10000) ** 2, "improved abc constant")
    print("With the one-row bound: packing base < 0.69442 and abc threshold > 6.7883")
    check_modern_comparison()


if __name__ == "__main__":
    main()
