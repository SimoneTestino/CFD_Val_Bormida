"""Read the provider's BTEX tabular edition and preserve its digest."""

import csv
import hashlib
import io

DAY = "2017-02-14T"
LIMIT = 30.0


def load_table(archive, dataset):
    """Preserve empty cells, including the last one, and reject broken records."""
    name = "datasets/" + dataset + ".tab"
    data = archive.read(name)
    _, marker, body = data.decode("utf-8-sig").partition("*/")
    if not marker:
        raise ValueError(f"{name} has no metadata terminator")
    reader = csv.reader(
        io.StringIO(body.lstrip("\r\n"), newline=""), delimiter="\t", strict=True
    )
    header = next(reader, [])
    if (
        not header
        or any(not key.strip() for key in header)
        or len(set(header)) != len(header)
    ):
        raise ValueError(f"{name} has an empty or ambiguous header")
    rows = []
    for row in reader:
        if not row:
            continue
        if len(row) != len(header):
            raise ValueError(
                f"{name}, table line {reader.line_num} has {len(row)} "
                f"{'cell' if len(row) == 1 else 'cells'} "
                f"for {len(header)} columns"
            )
        rows.append(dict(zip(header, row, strict=True)))
    if not rows:
        raise ValueError(f"{name} contains no records")
    return rows, hashlib.sha256(data).hexdigest()
