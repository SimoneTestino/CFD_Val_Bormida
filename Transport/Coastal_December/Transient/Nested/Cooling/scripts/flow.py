"""Binary transfer and state checks for a serial OpenFOAM v2512 nested experiment."""

from __future__ import annotations
from hashlib import sha256
from pathlib import Path
import os
import subprocess as sp
from tempfile import TemporaryDirectory
import numpy as np
from episodes import require

ARMS = {"passive": (0, 1), "active": (1, 1), "insulated": (1, 0)}
BOUNDARY = ("west", "east", "south", "north", "ground", "top")
START = b"NESTED-FLOW-BEGIN\n"
NAMES = "step co dn umax qmin qmax local mean tendency exterior exchange flux".split()
SCHEMES = """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes {default none; div(phi,U) Gauss upwind; div(phi,q) Gauss upwind;}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
fluxRequired { default no; p; q; }
"""
SOLUTION = """
solvers
{
    p
    {
        solver GAMG;
        tolerance 1e-9;
        relTol 0;
        maxIter 160;
        smoother DICGaussSeidel;
        cacheAgglomeration true;
        nCellsInCoarsestLevel 64;
        agglomerator faceAreaPair;
        mergeLevels 1;
        log 0;
    }
    "(q|U)"
    {
        solver smoothSolver;
        smoother symGaussSeidel;
        maxIter 160;
        nSweeps 2;
        tolerance 1e-10;
        relTol 0;
        log 0;
    }
}
"""


def foam(path, typ, body):
    path.write_text(
        f"FoamFile\n{{version 2.0; format ascii; class {typ}; object {path.name};}}\n"
        + body
        + "\n"
    )


def case(
    folder,
    mesh,
    arm,
    step,
    duration,
    nprobe,
    resume,
    correctors=2,
    passes=2,
    layer_solver=True,
):
    for sub in ("0", "system", "constant"):
        (folder / sub).mkdir()
    require(
        mesh.resolve().is_dir() and arm in ARMS and step > 0 and duration % step == 0,
        "Invalid case",
    )
    (folder / "constant/polyMesh").symlink_to(mesh.resolve(), target_is_directory=True)
    b, s = ARMS[arm]
    foam(
        folder / "system/controlDict",
        "dictionary",
        f"""application valleyCoolingFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {duration};
deltaT {step}; writeControl timeStep; writeInterval 100000;
runTimeModifiable no; writePrecision 15;
probes {nprobe}; continueField {"yes" if resume else "no"};
layerSolver {"yes" if layer_solver else "no"};
pressureCorrectors {correctors}; pressurePasses {passes}; buoyancySwitch {b}; surfaceSwitch {s};
""",
    )
    foam(folder / "system/fvSchemes", "dictionary", SCHEMES)
    foam(folder / "system/fvSolution", "dictionary", SOLUTION)
    for name, unit in (
        ("U", "0 1 -1 0 0 0 0"),
        ("p", "0 2 -2 0 0 0 0"),
        ("q", "0 0 0 1 0 0 0"),
    ):
        val = "(0 0 0)" if name == "U" else "0"
        kind = "volVectorField" if name == "U" else "volScalarField"
        body = (
            f"dimensions [{unit}];\ninternalField uniform {val};\nboundaryField\n{{\n"
        )
        for patch in BOUNDARY:
            if name == "p":
                bc = "type zeroGradient;"
            elif patch in ("ground", "top"):
                bc = "type slip;" if name == "U" else "type zeroGradient;"
            else:
                bc = (
                    f"type mixed; refValue uniform {val}; refGradient uniform {val}; "
                    f"valueFraction uniform 1; value uniform {val};"
                )
            body += patch + " { " + bc + " }\n"
        foam(folder / "0" / name, kind, body + "}")


def binary(a):
    x = np.asarray(a, dtype="<f8", order="C")
    require(np.isfinite(x).all(), "Non-finite buffer")
    return x.tobytes()


def weather(snap, n):
    require(
        len(snap) == 5
        and snap[0].shape == (n, 3)
        and all(x.shape == (n,) for x in snap[1:]),
        "Input shape",
    )
    return b"".join(binary(a) for a in snap)


def budget(log, count):
    text = log.decode("utf-8", "replace")
    if any(
        v in text
        for v in ("FOAM FATAL", "FOAM Warning", "not converged", "singularity")
    ):
        raise RuntimeError("Warning in solver output\n" + text[-1200:])
    lines = [
        line.split() for line in text.splitlines() if line.startswith("nestedBudget ")
    ]
    raw = np.array([r[1:] for r in lines], float)
    start = [
        float(v.split()[1]) for v in text.splitlines() if v.startswith("initialDiv ")
    ]
    require(
        raw.shape == (count, len(NAMES)) and np.isfinite(raw).all() and len(start) == 1,
        "Solver record",
    )
    x = dict(zip(NAMES, raw.T, strict=True))
    require(np.array_equal(x["step"], np.arange(count) + 1), "Missing time step")
    err = x["tendency"] + x["exterior"] - x["exchange"] - x["flux"]
    scale = sum(abs(x[k]) for k in ("tendency", "exterior", "exchange", "flux"))
    return dict(
        steps=count,
        initial_div_s=start[0],
        max_courant=float(max(x["co"])),
        max_velocity_m_s=float(max(x["umax"])),
        max_edge_correction_m_s=float(max(abs(x["dn"]))),
        theta_range_K=[float(min(x["qmin"]) + 280), float(max(x["qmax"]) + 280)],
        peak_div_s=float(max(x["local"])),
        mean_div_s=float(max(x["mean"])),
        thermal_terms_K_m3_s={
            k: float(x[k].mean()) for k in ("tendency", "exterior", "exchange", "flux")
        },
        abs_thermal_residual_K_m3_s=float(max(abs(err))),
        relative_thermal_l1=float(abs(err).sum() / max(1.0, scale.sum())),
    )


def advance(
    work,
    mesh,
    rate,
    drag,
    probes,
    faces,
    start,
    end,
    arm,
    step,
    duration,
    previous=None,
    corrections=(2, 2),
    layer_solver=True,
):
    n = len(rate)
    require(
        len(drag) == n and np.min(rate) >= 0 and np.min(drag) >= 0, "Nonnegative rates"
    )
    require(
        step > 0
        and duration % step == 0
        and 1 <= len(probes) <= 128
        and np.max(probes) < n
        and np.min(probes) >= 0
        and (np.asarray(probes) % 1 == 0).all(),
        "Control",
    )
    env = dict(os.environ)
    if env.get("WIND_FOAM_LIBRARY_PATH"):
        env["DYLD_LIBRARY_PATH"] = env["WIND_FOAM_LIBRARY_PATH"]
    size = (n * 5 + faces) * 8
    require(previous is None or len(previous) == size, "Bad initial fields")
    forcing = b"".join(
        [binary(probes), binary(rate), binary(drag), weather(start, n), weather(end, n)]
    )
    with TemporaryDirectory(prefix="advance-", dir=work) as trial:
        folder = Path(trial)
        case(
            folder,
            mesh,
            arm,
            step,
            duration,
            len(probes),
            previous is not None,
            *corrections,
            layer_solver,
        )
        proc = sp.run(
            ["valleyCoolingFoam", "-case", str(folder)],
            env=env,
            input=forcing + (previous or b""),
            stdout=sp.PIPE,
            stderr=sp.STDOUT,
            timeout=max(240, 9 * duration),
        )
    if proc.returncode or START not in proc.stdout:
        raise RuntimeError(
            f"Native exit {proc.returncode}\n"
            + proc.stdout[-2200:].decode("utf-8", "replace")
        )
    log, payload = proc.stdout.split(START, 1)
    count = duration // step
    diag = budget(log, count)
    line = next(
        item for item in log.splitlines() if item.startswith(b"pressureIterations ")
    )
    diag.update(layer_solver=layer_solver, pressure_iterations=int(line.split()[1]))
    obs_bytes = (count + 1) * len(probes) * 4 * 8
    require(len(payload) == size + obs_bytes, "Malformed result")
    require(np.isfinite(np.frombuffer(payload, "<f8")).all(), "Bad result")
    observations = (
        np.frombuffer(payload, "<f8", count=obs_bytes // 8)
        .reshape((count + 1, len(probes), 4))
        .copy()
    )
    state = payload[obs_bytes:]
    diag.update(
        state_sha256=sha256(state).hexdigest(),
        previous_sha256=sha256(previous).hexdigest() if previous is not None else None,
        forcing_sha256=sha256(forcing).hexdigest(),
    )
    return diag, observations, state
