"""Unit tests for the responder statistical analysis."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import statistical_analysis as stats


class StatisticalAnalysisTests(unittest.TestCase):
    def test_mann_whitney_detects_separated_groups(self) -> None:
        u_statistic, p_value = stats.mann_whitney_u(
            [10, 11, 12, 13, 14], [1, 2, 3, 4, 5]
        )
        self.assertEqual(u_statistic, 25.0)
        self.assertLess(p_value, 0.05)

    def test_mann_whitney_handles_identical_tied_groups(self) -> None:
        u_statistic, p_value = stats.mann_whitney_u(
            [1, 1, 2, 2], [1, 1, 2, 2]
        )
        self.assertEqual(u_statistic, 8.0)
        self.assertEqual(p_value, 1.0)

    def test_benjamini_hochberg(self) -> None:
        adjusted = stats.benjamini_hochberg([0.04, 0.001, 0.03, 0.5, 0.01])
        expected = [0.05, 0.005, 0.05, 0.5, 0.025]
        for observed, target in zip(adjusted, expected):
            self.assertAlmostEqual(observed, target)

    def test_compare_groups_marks_adjusted_significance(self) -> None:
        groups = {
            population: {
                "yes": [20 + index for index in range(20)],
                "no": [index for index in range(20)],
            }
            for population in stats.POPULATIONS
        }
        comparisons = stats.compare_groups(groups)
        self.assertEqual(len(comparisons), 5)
        self.assertTrue(all(item.significant for item in comparisons))

    def test_boxplot_writes_svg(self) -> None:
        groups = {
            population: {
                "yes": [20 + index for index in range(10)],
                "no": [10 + index for index in range(10)],
            }
            for population in stats.POPULATIONS
        }
        comparisons = stats.compare_groups(groups)
        with tempfile.TemporaryDirectory() as directory:
            output_path = Path(directory) / "plot.svg"
            stats.create_boxplot(groups, comparisons, output_path)
            contents = output_path.read_text(encoding="utf-8")
        self.assertIn("<svg", contents)
        self.assertIn("b_cell", contents)
        self.assertIn("Relative frequency (%)", contents)


if __name__ == "__main__":
    unittest.main()
