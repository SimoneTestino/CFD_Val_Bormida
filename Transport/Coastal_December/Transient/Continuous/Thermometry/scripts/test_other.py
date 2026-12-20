"""Portable independent checks on the second weather input."""

from hashlib import sha256
import json
from math import isclose, fsum
import unittest

from check_screen import DATA, SITES, ensure, replay, packets


DIGESTS = {
    "5197": "31e6c0c5c4fb24e8c8c41fa85ee237f83fc822028a9f6c748e357b6a29da138d",
    "5198": "53d26a4f14784ca909cee907bc28aac61e6e1a2b9f64dfa99ef739c6169f1006",
    "5199": "b6dbc3ad0c91e1337466c0d6396da41efe07f2357acc29708e68c49dad493464",
    "5200": "55c19d6de086355259a5780bc130c799dcaa06ec4f6b544907f43638bd5b3239",
    "5201": "fcb9a1ae1b3c6288da7ce2697a879157ec6380301108442905c7589383586940",
    "ground": "fb61468970518441fc000d39276a67934956d8ac4874cdb7c6f20feea296ef86",
}


def load():
    return json.loads((DATA / "icon.json").read_bytes())


def verify(other):
    raw, wrf = packets()
    ensure(
        other["input_hash"]
        == sha256((DATA / "contrast.json").read_bytes()).hexdigest(),
        "WRF results changed",
    )
    ensure(
        other["instant_deg_C"] == ["bilinear", "nearest coordinate"], "Sampling names"
    )
    ensure(
        {k: v["digest"] for k, v in other["sources"].items()} == DIGESTS,
        "Tile identity",
    )
    meta = json.loads((DATA / "receipts.json").read_bytes())
    for k in SITES:
        sites = other["sites"][k]
        x, y, w = zip(
            *(
                (3 + i * 0.025, 33.7 + j * 0.02, q)
                for (i, j), q in zip(sites["corners"], sites["weights"], strict=True)
            ),
            strict=True,
        )
        ensure(
            len(w) == 4 and min(w) >= 0 and isclose(sum(w), 1, abs_tol=1e-12),
            "Bilinear weights",
        )
        for vals, name in [
            (x, "longitude"),
            (y, "latitude"),
            (sites["neighbours_m"], "height"),
        ]:
            estimate = fsum(a * b for a, b in zip(vals, w, strict=True))
            reference = (
                sites["model_height_m"] if name == "height" else meta[k]["site"][name]
            )
            ensure(
                isclose(estimate, reference, abs_tol=1e-9, rel_tol=0),
                "Bilinear coordinates",
            )
        ensure(
            w[sites["nearest"]] == max(w)
            and sites["nearest_height_m"] == sites["neighbours_m"][sites["nearest"]]
            and min(sites["neighbours_m"]) > 0,
            "Nearest land choice",
        )
    return replay(raw, wrf, other)


class Alternative(unittest.TestCase):
    def test_summaries(self):
        self.assertEqual(verify(load()), 864)

    def test_same_observations(self):
        d = load()
        d["comparisons"]["later"]["hour"]["thermometers"]["ME00077"]["observed"] += 0.1
        with self.assertRaisesRegex(ValueError, "Station reference"):
            verify(d)

    def test_identity(self):
        d = load()
        d["sources"]["5197"]["digest"] = "substitute"
        with self.assertRaisesRegex(ValueError, "Tile identity"):
            verify(d)

    def test_geometry(self):
        d = load()
        d["sites"]["ME00075"]["corners"][0][0] += 1
        with self.assertRaisesRegex(ValueError, "Bilinear coordinates"):
            verify(d)

    def test_endpoint(self):
        d = load()
        d["hours"]["2026-12-18T23:00:00Z"]["model_C"]["ME00325"][0] += 1
        with self.assertRaisesRegex(ValueError, "Paired model mean"):
            verify(d)

    def test_positive_count(self):
        d = load()
        d["comparisons"]["later"]["nearest"]["both"]["counts"]["other_warm"] += 1
        with self.assertRaisesRegex(ValueError, "Sign table"):
            verify(d)


if __name__ == "__main__":
    unittest.main()
