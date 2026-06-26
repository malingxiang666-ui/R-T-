import math
import unittest

from scripts.su2_lattice_search import (
    Candidate,
    coeffs_to_complex,
    diamond_distance_su2,
    enumerate_lattice_candidates,
    search_rz_unit_candidates,
    search_k_range,
    target_identity,
    target_rz,
)


class Su2LatticeSearchTests(unittest.TestCase):
    def test_coeffs_to_complex_decodes_zeta_basis(self):
        self.assertAlmostEqual(coeffs_to_complex((1, 0, 0, 0), 0), 1.0 + 0.0j)
        self.assertAlmostEqual(
            coeffs_to_complex((0, 1, 0, 0), 0),
            complex(math.sqrt(0.5), math.sqrt(0.5)),
        )
        self.assertAlmostEqual(coeffs_to_complex((0, 0, 1, 0), 0), 1.0j)

    def test_diamond_distance_is_zero_for_same_candidate(self):
        candidate = Candidate((1, 0, 0, 0), (0, 0, 0, 0), 0)

        self.assertAlmostEqual(diamond_distance_su2(candidate.u1, candidate.u2, *target_identity()), 0.0)

    def test_enumeration_finds_identity_at_k_zero(self):
        candidates = list(
            enumerate_lattice_candidates(
                target_identity(),
                epsilon=1e-7,
                k=0,
                coeff_bound=1,
                max_results=10,
            )
        )

        self.assertTrue(any(abs(c.u1 - 1.0) < 1e-12 and abs(c.u2) < 1e-12 for c in candidates))

    def test_enumeration_rejects_orthogonal_candidate_for_identity(self):
        candidate = Candidate((0, 0, 0, 0), (1, 0, 0, 0), 0)

        self.assertGreater(diamond_distance_su2(candidate.u1, candidate.u2, *target_identity()), 0.9)

    def test_search_k_range_stops_after_first_nonempty_k(self):
        results = list(
            search_k_range(
                target_identity(),
                epsilon=1e-7,
                k_min=0,
                k_max=2,
                coeff_bound=1,
                max_results=10,
            )
        )

        self.assertTrue(results)
        self.assertTrue(all(candidate.k == 0 for candidate in results))

    def test_target_rz_accepts_arbitrary_angle(self):
        v1, v2 = target_rz(0.37)

        self.assertAlmostEqual(abs(v1), 1.0)
        self.assertAlmostEqual(abs(v2), 0.0)

    def test_rz_unit_search_finds_identity_phase(self):
        candidates = list(
            search_rz_unit_candidates(
                theta=0.0,
                epsilon=1e-7,
                k=0,
                coeff_bound=1,
                max_results=10,
            )
        )

        self.assertTrue(any(abs(c.u1 - 1.0) < 1e-12 and abs(c.u2) < 1e-12 for c in candidates))


if __name__ == "__main__":
    unittest.main()
