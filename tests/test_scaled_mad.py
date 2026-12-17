"""Unit tests for scaled_mad."""

import numpy as np
import pytest

from median_filter import scaled_mad


class TestScaledMAD:
    def test_constant(self):
        """Constant array → MAD = 0."""
        assert scaled_mad(np.ones(100)) == pytest.approx(0.0)

    def test_known_value(self):
        """
        For x = [0, 1, 2, 3, 4], median = 2,
        |x - 2| = [2, 1, 0, 1, 2], median = 1, scaled = 1.4826.
        """
        assert scaled_mad(np.array([0.0, 1.0, 2.0, 3.0, 4.0])) == pytest.approx(1.4826)

    def test_nan_handling(self):
        """NaNs should be ignored."""
        x = np.array([1.0, 2.0, np.nan, 3.0, 4.0])
        assert np.isfinite(scaled_mad(x))

    def test_empty_raises(self):
        """Empty array should raise ValueError."""
        with pytest.raises(ValueError, match="must not be empty"):
            scaled_mad(np.array([]))

    def test_single_value(self):
        """Single value → MAD = 0."""
        assert scaled_mad(np.array([42.0])) == pytest.approx(0.0)

    def test_two_values(self):
        """Two values: |x - median| are equal, MAD = that value × 1.4826."""
        x = np.array([0.0, 10.0])
        assert scaled_mad(x) == pytest.approx(5.0 * 1.4826)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])