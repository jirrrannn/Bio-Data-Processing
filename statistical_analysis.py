#!/usr/bin/env python3
"""Compare PBMC cell frequencies in miraclib responders and non-responders."""

from __future__ import annotations

import math
import sqlite3
from dataclasses import dataclass
from pathlib import Path
from statistics import NormalDist, median


ROOT = Path(__file__).resolve().parent
DB_PATH = ROOT / "cell_counts.db"
PLOT_PATH = ROOT / "cell_frequency_boxplots.svg"
POPULATIONS = ("b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte")
ALPHA = 0.05

COHORT_QUERY = """
SELECT cf.population, cf.percentage, LOWER(su.response)
FROM cell_frequencies AS cf
JOIN samples AS s ON s.sample_id = cf.sample
JOIN subjects AS su ON su.subject_pk = s.subject_pk
WHERE LOWER(su.indication) = 'melanoma'
  AND LOWER(su.treatment) = 'miraclib'
  AND UPPER(s.sample_type) = 'PBMC'
  AND LOWER(su.response) IN ('yes', 'no')
ORDER BY cf.population, su.response, cf.sample
"""


@dataclass
class Comparison:
    population: str
    responder_n: int
    non_responder_n: int
    responder_median: float
    non_responder_median: float
    median_difference: float
    u_statistic: float
    p_value: float
    adjusted_p_value: float = math.nan
    significant: bool = False


def mann_whitney_u(first: list[float], second: list[float]) -> tuple[float, float]:
    """Return first-group U and a two-sided tie-corrected asymptotic p-value."""
    if not first or not second:
        raise ValueError("Both comparison groups must contain observations")
    combined = [(value, 0) for value in first] + [
        (value, 1) for value in second
    ]
    combined.sort(key=lambda item: item[0])
    first_rank_sum = 0.0
    tie_term = 0
    position = 0
    while position < len(combined):
        end = position + 1
        while end < len(combined) and combined[end][0] == combined[position][0]:
            end += 1
        average_rank = ((position + 1) + end) / 2
        first_rank_sum += average_rank * sum(
            group == 0 for _, group in combined[position:end]
        )
        tie_size = end - position
        tie_term += tie_size**3 - tie_size
        position = end

    n_first, n_second = len(first), len(second)
    total_n = n_first + n_second
    u_statistic = first_rank_sum - n_first * (n_first + 1) / 2
    expected_u = n_first * n_second / 2
    variance = (n_first * n_second / 12) * (
        total_n + 1 - tie_term / (total_n * (total_n - 1))
    )
    if variance == 0:
        return u_statistic, 1.0
    # The 0.5 term is the standard continuity correction.
    z_score = max(0.0, abs(u_statistic - expected_u) - 0.5) / math.sqrt(
        variance
    )
    p_value = 2 * (1 - NormalDist().cdf(z_score))
    return u_statistic, max(0.0, min(1.0, p_value))


def benjamini_hochberg(p_values: list[float]) -> list[float]:
    """Adjust p-values while preserving their original order."""
    count = len(p_values)
    adjusted = [0.0] * count
    running_minimum = 1.0
    ranked_indices = sorted(range(count), key=p_values.__getitem__)
    for rank in range(count, 0, -1):
        index = ranked_indices[rank - 1]
        running_minimum = min(
            running_minimum, p_values[index] * count / rank
        )
        adjusted[index] = min(1.0, running_minimum)
    return adjusted


def fetch_groups(
    connection: sqlite3.Connection,
) -> dict[str, dict[str, list[float]]]:
    groups = {
        population: {"yes": [], "no": []} for population in POPULATIONS
    }
    for population, percentage, response in connection.execute(COHORT_QUERY):
        groups[population][response].append(float(percentage))
    return groups


def compare_groups(
    groups: dict[str, dict[str, list[float]]],
) -> list[Comparison]:
    comparisons = []
    for population in POPULATIONS:
        responders = groups[population]["yes"]
        non_responders = groups[population]["no"]
        u_statistic, p_value = mann_whitney_u(responders, non_responders)
        responder_median = median(responders)
        non_responder_median = median(non_responders)
        comparisons.append(
            Comparison(
                population,
                len(responders),
                len(non_responders),
                responder_median,
                non_responder_median,
                responder_median - non_responder_median,
                u_statistic,
                p_value,
            )
        )
    adjusted = benjamini_hochberg([item.p_value for item in comparisons])
    for item, adjusted_p in zip(comparisons, adjusted):
        item.adjusted_p_value = adjusted_p
        item.significant = adjusted_p < ALPHA
    return comparisons


def percentile(values: list[float], probability: float) -> float:
    ordered = sorted(values)
    position = (len(ordered) - 1) * probability
    lower, upper = math.floor(position), math.ceil(position)
    if lower == upper:
        return ordered[lower]
    fraction = position - lower
    return ordered[lower] * (1 - fraction) + ordered[upper] * fraction


def box_statistics(values: list[float]) -> tuple[float, float, float, float, float]:
    q1, center, q3 = (
        percentile(values, probability) for probability in (0.25, 0.5, 0.75)
    )
    iqr = q3 - q1
    low = min(value for value in values if value >= q1 - 1.5 * iqr)
    high = max(value for value in values if value <= q3 + 1.5 * iqr)
    return low, q1, center, q3, high


def create_boxplot(
    groups: dict[str, dict[str, list[float]]],
    comparisons: list[Comparison],
    output_path: Path = PLOT_PATH,
) -> None:
    """Create a five-panel SVG boxplot without third-party dependencies."""
    width, height = 1400, 430
    left, top, plot_height = 60, 75, 270
    panel_width = (width - left - 25) / len(POPULATIONS)
    colors = {"no": "#64748b", "yes": "#0f9d8b"}
    results = {item.population: item for item in comparisons}
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}">',
        "<style>text{font-family:Arial,sans-serif;fill:#172033}"
        ".title{font-size:22px;font-weight:700}.axis{font-size:12px}"
        ".label{font-size:14px;font-weight:600}.note{font-size:11px}</style>",
        '<rect width="100%" height="100%" fill="#fff"/>',
        '<text x="60" y="32" class="title">Melanoma PBMC cell frequencies: '
        "miraclib response groups</text>",
    ]
    for panel_index, population in enumerate(POPULATIONS):
        panel_x = left + panel_index * panel_width
        values = groups[population]["no"] + groups[population]["yes"]
        axis_max = max(10.0, math.ceil(max(values) / 5) * 5)

        def y(value: float) -> float:
            return top + plot_height * (1 - value / axis_max)

        for tick_index in range(5):
            tick = axis_max * tick_index / 4
            tick_y = y(tick)
            svg.extend(
                [
                    f'<line x1="{panel_x:.1f}" y1="{tick_y:.1f}" '
                    f'x2="{panel_x + panel_width - 15:.1f}" y2="{tick_y:.1f}" '
                    'stroke="#e5e9f0"/>',
                    f'<text x="{panel_x - 5:.1f}" y="{tick_y + 4:.1f}" '
                    f'text-anchor="end" class="axis">{tick:.0f}</text>',
                ]
            )
        for group_index, response in enumerate(("no", "yes")):
            center_x = panel_x + panel_width * (0.34 + 0.30 * group_index)
            low, q1, center, q3, high = box_statistics(
                groups[population][response]
            )
            svg.extend(
                [
                    f'<line x1="{center_x:.1f}" y1="{y(low):.1f}" '
                    f'x2="{center_x:.1f}" y2="{y(high):.1f}" '
                    'stroke="#27364d" stroke-width="2"/>',
                    f'<line x1="{center_x - 13:.1f}" y1="{y(low):.1f}" '
                    f'x2="{center_x + 13:.1f}" y2="{y(low):.1f}" '
                    'stroke="#27364d"/>',
                    f'<line x1="{center_x - 13:.1f}" y1="{y(high):.1f}" '
                    f'x2="{center_x + 13:.1f}" y2="{y(high):.1f}" '
                    'stroke="#27364d"/>',
                    f'<rect x="{center_x - 21:.1f}" y="{y(q3):.1f}" '
                    f'width="42" height="{y(q1) - y(q3):.1f}" '
                    f'fill="{colors[response]}" fill-opacity=".72" '
                    'stroke="#27364d"/>',
                    f'<line x1="{center_x - 21:.1f}" y1="{y(center):.1f}" '
                    f'x2="{center_x + 21:.1f}" y2="{y(center):.1f}" '
                    'stroke="#fff" stroke-width="3"/>',
                    f'<text x="{center_x:.1f}" y="365" text-anchor="middle" '
                    f'class="axis">{"Non-resp." if response == "no" else "Resp."}'
                    "</text>",
                ]
            )
        result = results[population]
        marker = "*" if result.significant else "ns"
        svg.extend(
            [
                f'<text x="{panel_x + (panel_width - 15) / 2:.1f}" y="58" '
                f'text-anchor="middle" class="label">{population}</text>',
                f'<text x="{panel_x + (panel_width - 15) / 2:.1f}" y="405" '
                f'text-anchor="middle" class="note">BH q='
                f'{result.adjusted_p_value:.3g} ({marker})</text>',
            ]
        )
    svg.extend(
        [
            '<text x="18" y="225" text-anchor="middle" class="label" '
            'transform="rotate(-90 18 225)">Relative frequency (%)</text>',
            '<text x="1375" y="28" text-anchor="end" class="note">'
            "* BH-adjusted p &lt; 0.05</text>",
            "</svg>",
        ]
    )
    output_path.write_text("\n".join(svg), encoding="utf-8")


def display_results(comparisons: list[Comparison]) -> None:
    header = (
        f"{'population':<12} {'n_resp':>7} {'n_nonresp':>9} "
        f"{'median_resp':>12} {'median_nonresp':>15} {'difference':>11} "
        f"{'U':>12} {'p_value':>11} {'BH_q':>11} {'significant':>11}"
    )
    print(header)
    print("-" * len(header))
    for item in comparisons:
        print(
            f"{item.population:<12} {item.responder_n:>7} "
            f"{item.non_responder_n:>9} {item.responder_median:>12.3f} "
            f"{item.non_responder_median:>15.3f} "
            f"{item.median_difference:>11.3f} {item.u_statistic:>12.1f} "
            f"{item.p_value:>11.3g} {item.adjusted_p_value:>11.3g} "
            f"{'yes' if item.significant else 'no':>11}"
        )
    significant = [item.population for item in comparisons if item.significant]
    print(
        f"\nSignificant populations at BH-adjusted alpha={ALPHA}: "
        f"{', '.join(significant) if significant else 'none'}"
    )
    print(
        "Test: two-sided Mann-Whitney U; Benjamini-Hochberg correction "
        "across five populations."
    )


def main() -> None:
    if not DB_PATH.is_file():
        raise FileNotFoundError(
            f"Database not found: {DB_PATH}. Run 'python load_data.py' first."
        )
    with sqlite3.connect(DB_PATH) as connection:
        groups = fetch_groups(connection)
    if any(
        not groups[population][response]
        for population in POPULATIONS
        for response in ("yes", "no")
    ):
        raise ValueError("The filtered cohort must contain both response groups")
    comparisons = compare_groups(groups)
    display_results(comparisons)
    create_boxplot(groups, comparisons)
    print(f"Boxplot saved to {PLOT_PATH.name}")


if __name__ == "__main__":
    main()
