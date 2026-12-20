"""The offline test must reject arithmetic errors even in plausible summaries."""

import unittest
import verify_windows as check


class Windows(unittest.TestCase):
    def setUp(self):
        self.v = check.read(check.HERE / "data/2ms.json")
        self.block = self.v["windows"]["first"]

    def reject(self, msg):
        with self.assertRaisesRegex(ValueError, msg):
            check.single("2ms", self.v)

    def test_decisions(self):
        for case, expected in (("2ms", True), ("3ms", True), ("1.5ms", False)):
            with self.subTest(case=case):
                doc = check.read(check.HERE / "data" / (case + ".json"))
                self.assertIs(check.single(case, doc)[1], expected)

    def test_decision_is_derived(self):
        self.v["stationary_support"] = False
        self.reject("two-window decision")

    def test_changed_interval(self):
        self.block["from_s"] -= 1
        self.reject("window start")

    def test_outlet_is_not_a_free_parameter(self):
        self.block["outlet_kg"] += 0.1
        self.reject("outer boundary flux")

    def test_dt_cannot_exceed_declared_ceiling(self):
        self.block["dt_max_s"] = 0.3
        self.reject("time step bounds")

    def test_time_weighting_survives_restart(self):
        self.v["windows"]["both"]["air_net_mae_kg_s"] += 0.1
        self.reject("air flux sum")

    def test_layers_cannot_move_at_fixed_total_mass(self):
        layers = self.block["signed_flux_by_layer_kg"]
        layers[25] += 0.1
        layers[26] -= 0.1
        self.reject("layer fractions")

    def test_unordered_bands(self):
        self.v["heights_agl_m"].reverse()
        self.reject("vertical coordinates")

    def test_cancelling_residuals(self):
        self.block["domain"]["integrated_absolute_relative"] = 0
        self.reject("absolute error bound")

    def test_scalar_divergence(self):
        self.block["tag_bounds"][1] = 1.01
        self.reject("window verdict")


if __name__ == "__main__":
    unittest.main()
