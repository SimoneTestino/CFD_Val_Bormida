"""Follow the controlled pairs and changes in NUMERICS.md."""

import gc
from argparse import ArgumentParser
from pathlib import Path

from local_flow import CONFIG, DATA, TRANSIENT, WINDOW, read, require, setup, tt, tt3, w

NEW = [("upwind", 30), ("blend", 60), ("blend", 30)]
PAIRS = [(5, "cengio"), (8, "ferrania")]


def run(a):
    a.data = TRANSIENT / "data"
    cc, rr, c, base = w.setup(a.project, a.native)
    stations = read(a.data / "stations.json")["sites"]
    for tag in a.cases:
        dx = CONFIG[tag][0]
        a.output = a.relief = a.study / tag
        geo, meta = setup(a, rr, c, base, tag)
        proof = read(DATA / f"wind-{tag}.json")
        require(proof["mesh"] == meta and len(proof["fields"]) == 24, "Unverified wind")
        a.receptor_folder = DATA / "numerics" / tag
        a.receptor_folder.mkdir(exist_ok=True, parents=True)
        a.window = WINDOW
        with tt.grid(rr, dx, WINDOW):
            for day, site in PAIRS:
                baseline = read(
                    DATA / "receptors" / tag / f"{day}-{site}-{dx}-split.json"
                )
                require(
                    len(baseline["hours"]) == 12 and baseline["step_s"] == 60,
                    "Baseline",
                )
                for scheme, step in NEW:
                    tt3.simulate(
                        a,
                        cc,
                        rr,
                        c,
                        base,
                        geo,
                        proof,
                        stations,
                        dx,
                        "split",
                        day,
                        site,
                        scheme=scheme,
                        step_s=step,
                    )
                    test = read(
                        a.receptor_folder
                        / f"{day}-{site}-{dx}-split-{scheme}-{step}.json"
                    )
                    for k in (
                        "day",
                        "site",
                        "resolution_m",
                        "mesh_sha256",
                        "inputs",
                        "columns",
                    ):
                        require(test[k] == baseline[k], f"Changed {k}")
                    require(
                        test["step_s"] == step and test["scheme"] == scheme,
                        "Scheme label",
                    )
                    for old, new in zip(baseline["hours"], test["hours"], strict=True):
                        require(
                            old["utc"] == new["utc"]
                            and old["phi_sha256"] == new["phi_sha256"],
                            "Wind alignment",
                        )
        del geo, proof
        gc.collect()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = ArgumentParser(description=__doc__)
    for key in ("project", "native", "profiles", "conditioned", "study", "network"):
        p.add_argument(key, type=lambda s: Path(s).resolve())
    p.add_argument("--cases", nargs="+", choices=list(CONFIG), default=list(CONFIG))
    run(p.parse_args())
