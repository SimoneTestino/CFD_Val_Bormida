"""Capture ten public OPAS wind streams in a new, user-specified directory."""

import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from observations import row_hash

STATIONS = {
    "1043": "SV-MAZZUCCA-MONTENOTTE",
    "1044": "SV-BRAGNO-MONTENOTTE",
    "1187": "SV-CAIRO-SANGUINETTI",
    "1045": "SV-CARCARE",
    "1047": "SV-PARASACCO-CENGIO",
}
COLUMNS = ["STR_DATA_OSSERVAZIONE", "VEL. VENTO", "DIR. VENTO", "VALIDAZIONE"]


def capture(root):
    root.mkdir(exist_ok=False)
    manifest = []
    for code, station in STATIONS.items():
        for channel in ("val", "nrt"):
            url = f"https://opas.isprambiente.it/ws/{channel}/{station}.json"
            blob = subprocess.check_output(
                ["curl", "-fsS", "--max-time", "25", "--max-filesize", "750000", url]
            )
            stamp = datetime.now(timezone.utc).isoformat()
            raw = json.loads(blob)
            assert raw and all(r["NOME_STAZIONE"] == station for r in raw)
            rows = [[r[k] for k in COLUMNS] for r in raw]
            usable = sum(v is not None for t, v, d, q in rows)
            filename = f"{code}-{channel}.json"
            wind = json.dumps(rows, ensure_ascii=False, separators=(",", ":"))+"\n"
            record = dict(
                station=station, code=code, channel=channel, source=url,
                source_sha256=sha256(blob).hexdigest(), provider="ARPAL via ISPRA OPAS",
                licence="IODL 2.0", utc=stamp, columns=COLUMNS, number=len(rows),
                available_speed=usable, first_label=rows[0][0], last_label=rows[-1][0],
                local=filename, wind_sha256=row_hash(rows),
            )
            (root/filename).write_bytes(wind.encode())
            manifest.append(record)
            (root/"sources.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False)+"\n")
            print(code, channel, usable, rows[0][0], rows[-1][0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("new_directory", type=Path)
    capture(cli.parse_args().new_directory)
