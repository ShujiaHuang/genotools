"""Tests for Clopper-Pearson CI in calc_carrier_rate.py.

Validates:
  1. Pure Python fallback vs scipy.stats.beta (tolerance 1e-6)
  2. Edge cases: k=0, k=n, n=0, n=1
  3. Known analytical formula for k=0
"""
import sys
import math
import pytest

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent.parent / "scripts"))
import calc_carrier_rate as mod


class TestClopperPearsonCI:
    """Core CI function tests."""

    def test_k_zero_formula(self):
        """k=0: upper = 1 - 0.05^(1/n), lower = 0."""
        for n in [1, 5, 10, 50, 100, 1000, 10000]:
            lo, hi, ct = mod.clopper_pearson_ci(0, n)
            expected_hi = 1.0 - 0.05 ** (1.0 / n)
            assert lo == 0.0
            assert abs(hi - expected_hi) < 1e-12
            assert ct == "one_sided_upper"

    def test_n_zero(self):
        """n=0: undefined."""
        lo, hi, ct = mod.clopper_pearson_ci(0, 0)
        assert ct == "undefined"

    def test_k_equals_n(self):
        """k=n: upper=1, lower>0."""
        for n in [1, 5, 10, 100]:
            lo, hi, ct = mod.clopper_pearson_ci(n, n)
            assert hi == 1.0
            assert lo > 0.0
            assert ct == "two_sided"

    def test_n1_k1(self):
        """n=1, k=1: lower = 0.025, upper = 1."""
        lo, hi, ct = mod.clopper_pearson_ci(1, 1)
        assert abs(lo - 0.025) < 1e-6
        assert hi == 1.0

    def test_n1_k0(self):
        """n=1, k=0: upper = 0.95."""
        lo, hi, ct = mod.clopper_pearson_ci(0, 1)
        assert lo == 0.0
        assert abs(hi - 0.95) < 1e-12

    def test_known_values(self):
        """Spot-check against published Clopper-Pearson tables."""
        # k=5, n=100: CI ≈ (0.0164, 0.1128)
        lo, hi, ct = mod.clopper_pearson_ci(5, 100)
        assert abs(lo - 0.01643) < 0.001
        assert abs(hi - 0.11284) < 0.001
        assert ct == "two_sided"

        # k=50, n=100: CI ≈ (0.3983, 0.6017)
        lo, hi, ct = mod.clopper_pearson_ci(50, 100)
        assert abs(lo - 0.3983) < 0.001
        assert abs(hi - 0.6017) < 0.001

    def test_ci_bounds_ordering(self):
        """Lower < upper for all valid inputs."""
        for n in [1, 2, 5, 10, 50, 100, 500]:
            for k in range(0, n + 1):
                lo, hi, ct = mod.clopper_pearson_ci(k, n)
                assert lo <= hi, f"CI inverted for k={k}, n={n}"
                assert 0.0 <= lo <= 1.0
                assert 0.0 <= hi <= 1.0


class TestPurePythonFallback:
    """Validate pure Python _beta_ppf against scipy."""

    @pytest.fixture(autouse=True)
    def check_scipy(self):
        try:
            from scipy.stats import beta
            self.scipy_beta = beta
        except ImportError:
            pytest.skip("scipy not installed")

    def test_fallback_vs_scipy_general(self):
        """0 < k < n: fallback matches scipy within 1e-6."""
        cases = [
            (1, 10), (3, 20), (5, 100), (10, 50),
            (25, 100), (50, 100), (75, 100), (99, 100),
            (1, 1000), (500, 1000), (999, 1000),
            (2, 5), (3, 7), (10, 11),
        ]
        for k, n in cases:
            # scipy reference
            ref_lo = float(self.scipy_beta.ppf(0.025, k, n - k + 1))
            ref_hi = float(self.scipy_beta.ppf(0.975, k + 1, n - k))
            # pure Python
            py_lo = mod._beta_ppf(0.025, k, n - k + 1)
            py_hi = mod._beta_ppf(0.975, k + 1, n - k)
            assert abs(py_lo - ref_lo) < 1e-6, f"lower mismatch k={k}, n={n}: {py_lo} vs {ref_lo}"
            assert abs(py_hi - ref_hi) < 1e-6, f"upper mismatch k={k}, n={n}: {py_hi} vs {ref_hi}"

    def test_fallback_vs_scipy_k_equals_n(self):
        """k=n: lower = beta.ppf(0.025, n, 1)."""
        for n in [1, 5, 10, 50, 100]:
            ref = float(self.scipy_beta.ppf(0.025, n, 1))
            py = mod._beta_ppf(0.025, n, 1)
            assert abs(py - ref) < 1e-6, f"k=n={n}: {py} vs {ref}"

    def test_betainc_accuracy(self):
        """_betainc_cf vs scipy betainc (regularized)."""
        from scipy.special import betainc as sp_betainc
        cases = [
            (2, 3, 0.5), (1, 1, 0.3), (5, 5, 0.5),
            (10, 20, 0.3), (0.5, 0.5, 0.7), (100, 100, 0.5),
            (1, 100, 0.01), (100, 1, 0.99),
        ]
        for a, b, x in cases:
            ref = float(sp_betainc(a, b, x))
            py = mod._betainc_cf(a, b, x)
            assert abs(py - ref) < 1e-8, f"I_{x}({a},{b}): {py} vs {ref}"