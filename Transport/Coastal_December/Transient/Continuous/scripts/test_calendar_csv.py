from datetime import datetime
import unittest
from check_calendar_csv import parse, classify

HEADER = '"Inizio rilevazione","Fine rilevazione","Valore","Dataset","Valido"'


def rows(kind, value):
    return [
        "Stazione,EXAMPLE",
        "Parametro," + kind,
        HEADER,
        "01/01/2026 00:00,01/01/2026 01:00," + value + ",Tutti i dati,Sì",
        "Dati letti,1",
        "Dati validi,1",
    ]


wind = rows("VENTO - INTENSITÀ MEDIA DEL VENTO (m/s)", ".5")
angle = rows(
    "VENTO - DIREZIONE DI PROVENIENZA DEL VENTO PREVALENTE (Gradi_Nord)", "360"
)


def decode(records):
    return parse("\r\n".join(records).encode("cp1252"), datetime(2026, 1, 1), 1)


class Delivery(unittest.TestCase):
    def test_exact_input(self):
        for result in (decode(wind + angle), decode(angle + wind)):
            d = datetime(2026, 1, 1)
            self.assertEqual(
                classify(result["speed"][d], result["direction"][d]), (5, "resolved")
            )

    def test_wrap(self):
        for angle in range(1, 361):
            i = (angle + 22) // 45 % 8
            for speed, first in [(0.5, 5), (2, 13), (5, 21)]:
                self.assertEqual(classify(speed, angle)[0], first + i)

    def test_uncertain_codes(self):
        self.assertEqual(classify(1.0, 0), (2, "code_zero"))
        self.assertEqual(classify(3.0, -1), (3, "code_minus_one"))
        self.assertEqual(classify(5.0, None), (4, "unreported"))
        self.assertEqual(classify(None, 89), (0, "unknown_speed"))
        self.assertEqual(classify(0.4, 0), (1, "calm"))

    def test_absence(self):
        a = decode(wind[:2] + ["Nessun dato presente"] + angle)
        self.assertEqual(a["speed"], {})

    def test_timing_and_quality(self):
        for text in ["01:00", "Sì", ".5", "Tutti i dati"]:
            bad = wind.copy()
            bad[3] = bad[3].replace(
                text,
                {
                    "01:00": "02:00",
                    "Sì": "No",
                    ".5": ".51",
                    "Tutti i dati": "Unverified",
                }[text],
            )
            with self.assertRaises(ValueError):
                decode(bad + angle)

    def test_failure_on_incomplete_files(self):
        for bad in (
            wind[:-1] + angle,
            angle + wind[:-1],
            angle + wind[:4] + wind[3:],
            angle + angle,
            wind + angle[:-1] + ["Dati validi,0"],
        ):
            with self.assertRaises(ValueError):
                decode(bad)


if __name__ == "__main__":
    unittest.main()
