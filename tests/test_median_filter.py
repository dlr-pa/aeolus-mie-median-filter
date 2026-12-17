"""Unit tests for median_filter_qc."""

import numpy as np
import pytest

from median_filter import median_filter_qc


class TestMedianFilterQC:
    def setup_method(self):
        """
        Create a 100-point profile with uniform wind = 10 m/s,
        then inject a single gross error at the centre.
        """
        self.n = 100
        self.along_track = np.linspace(0, 10, self.n)
        self.center_alt = np.linspace(0, 10, self.n)
        self.wind = np.full(self.n, 10.0)
        self.wind[50] = 200.0

    def test_outlier_detected(self):
        """The injected outlier must be flagged."""
        mask, _, _ = median_filter_qc(
            self.along_track, self.center_alt, self.wind,
            k=10, deviation_threshold=5.0, smad_threshold=5.0,
            speed_threshold=150.0,
        )
        assert mask[50]

    def test_normal_points_not_flagged(self):
        """Most normal points should pass (only outlier + maybe 1 neighbour)."""
        mask, _, _ = median_filter_qc(
            self.along_track, self.center_alt, self.wind,
            k=10, deviation_threshold=5.0, smad_threshold=5.0,
            speed_threshold=150.0,
        )
        assert mask.sum() <= 3

    def test_local_median_close_to_true(self):
        """For uniform wind, the local median should be ≈ 10 (away from outlier)."""
        _, local_median, _ = median_filter_qc(
            self.along_track, self.center_alt, self.wind, k=10,
        )
        assert np.allclose(local_median[0:40], 10.0, atol=0.1)

    def test_speed_threshold_only(self):
        """All winds above speed_threshold should be caught by criterion 3 alone."""
        wind = np.full(self.n, 200.0)
        mask, _, _ = median_filter_qc(
            self.along_track, self.center_alt, wind,
            k=10, deviation_threshold=1000.0, smad_threshold=1000.0,
            speed_threshold=150.0,
        )
        assert mask.all()

    def test_no_outliers_uniform_wind(self):
        """Uniform wind well below all thresholds → no outliers."""
        wind = np.full(self.n, 5.0)
        mask, _, _ = median_filter_qc(
            self.along_track, self.center_alt, wind,
            k=10, deviation_threshold=8.0, smad_threshold=40.0,
            speed_threshold=130.0,
        )
        assert not mask.any()

    def test_mismatched_lengths(self):
        """Mismatched input lengths should raise ValueError."""
        with pytest.raises(ValueError, match="equal length"):
            median_filter_qc(np.ones(10), np.ones(9), np.ones(10), k=5)

    def test_k_too_large(self):
        """k >= n should raise ValueError."""
        with pytest.raises(ValueError, match="must exceed k"):
            median_filter_qc(np.ones(5), np.ones(5), np.ones(5), k=10)

    def test_k_zero(self):
        """k = 0 should raise ValueError."""
        with pytest.raises(ValueError, match="k must be >= 1"):
            median_filter_qc(np.ones(10), np.ones(10), np.ones(10), k=0)

    def test_neighbors_shape(self):
        """Neighbors array should have shape (n, k)."""
        k = 12
        _, _, neighbors = median_filter_qc(
            self.along_track, self.center_alt, self.wind, k=k,
        )
        assert neighbors.shape == (self.n, k)

    def test_no_self_in_neighbors(self):
        """The point itself should not appear in its own neighbour list."""
        k = 10
        _, _, neighbors = median_filter_qc(
            self.along_track, self.center_alt, self.wind, k=k,
        )
        for i in range(self.n):
            assert i not in neighbors[i]

    def test_returns_bool_array(self):
        """outlier_mask should be a boolean array."""
        mask, _, _ = median_filter_qc(
            self.along_track, self.center_alt, self.wind, k=10,
        )
        assert mask.dtype == bool

    def test_returns_float_arrays(self):
        """local_median should be a float array."""
        _, local_median, _ = median_filter_qc(
            self.along_track, self.center_alt, self.wind, k=10,
        )
        assert local_median.dtype == np.float64


if __name__ == "__main__":
    pytest.main([__file__, "-v"])