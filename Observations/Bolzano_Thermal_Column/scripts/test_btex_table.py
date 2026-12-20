"""Provider-format edge cases for the Bolzano series reader."""

import csv
import hashlib
import io
import unittest
from zipfile import ZipFile

from btex_table import load_table


def parse(payload):
    with ZipFile(io.BytesIO(), "w") as archive:
        archive.writestr("datasets/test.tab", payload)
        return load_table(archive, "test")


class TableTests(unittest.TestCase):
    def test_empty_last_cell_is_present(self):
        for ending in (b"", b"\n", b"\r\n\r\n"):
            with self.subTest(ending=ending):
                data = b"/* BTEX */\nsite\tSF6 [pptv]\na\t39\nb\t" + ending
                rows, digest = parse(data)
                self.assertEqual(rows[1], {"site": "b", "SF6 [pptv]": ""})
                self.assertEqual(digest, hashlib.sha256(data).hexdigest())

    def test_missing_cell_is_invalid(self):
        with self.assertRaisesRegex(ValueError, "line 3 has 1 cell for 2"):
            parse(b"/* BTEX */\nsite\tSF6 [pptv]\na\t39\nb\n")

    def test_extra_cell_is_invalid(self):
        with self.assertRaisesRegex(ValueError, "line 2 has 3 cells for 2"):
            parse(b"/* BTEX */\nsite\tpollutant\na\t42\t\n")

    def test_empty_and_duplicate_headers_are_invalid(self):
        for header in (b"site\tsite", b"site\t", b" \tvalue", b""):
            with self.subTest(header=header), self.assertRaises(ValueError):
                parse(b"/* BTEX */\n" + header + b"\na\t42")

    def test_quoted_text_and_spaces_are_preserved(self):
        raw = '\ufeff/* ok */\r\nid\tlabel\r\n1\t"a\tb"\r\n2\t off '
        rows, _ = parse(raw.encode("utf-8"))
        self.assertEqual([r["label"] for r in rows], ["a\tb", " off "])

    def test_missing_terminator(self):
        with self.assertRaisesRegex(ValueError, "terminator"):
            parse(b"ID\tvalue\nA\t2\n")

    def test_truncated_quotation(self):
        with self.assertRaises(csv.Error):
            parse(b'/* ok */\nID\tvalue\na\t"3')

    def test_empty_dataset(self):
        with self.assertRaisesRegex(ValueError, "no records"):
            parse(b"/* ok */\nID\tvalue\n")


if __name__ == "__main__":
    unittest.main()
