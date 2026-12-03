"""Shape-preserving cubic interpolation on strictly increasing knots."""

from collections.abc import Sequence


def monotone_slopes(x: Sequence[float], y: Sequence[float]) -> list[float]:
    """Use endpoint secants and weighted harmonic interior slopes."""
    count = len(x)
    if count == 2:
        slope = (y[1] - y[0]) / (x[1] - x[0])
        return [slope, slope]
    widths = [x[index + 1] - x[index] for index in range(count - 1)]
    secants = [(y[index + 1] - y[index]) / widths[index] for index in range(count - 1)]
    slopes = [0.0] * count
    slopes[0] = secants[0]
    slopes[-1] = secants[-1]
    for index in range(1, count - 1):
        if secants[index - 1] * secants[index] <= 0.0:
            slopes[index] = 0.0
        else:
            weight_left = 2.0 * widths[index] + widths[index - 1]
            weight_right = widths[index] + 2.0 * widths[index - 1]
            slopes[index] = (weight_left + weight_right) / (
                weight_left / secants[index - 1] + weight_right / secants[index]
            )
    return slopes


def hermite_value(
    t: float, width: float, left: float, right: float, left_slope: float, right_slope: float
) -> float:
    """Evaluate the segment at fractional position t."""
    t2, t3 = t * t, t * t * t
    h00 = 2.0 * t3 - 3.0 * t2 + 1.0
    h10 = t3 - 2.0 * t2 + t
    h01 = -2.0 * t3 + 3.0 * t2
    h11 = t3 - t2
    return (
        h00 * left
        + h10 * width * left_slope
        + h01 * right
        + h11 * width * right_slope
    )
