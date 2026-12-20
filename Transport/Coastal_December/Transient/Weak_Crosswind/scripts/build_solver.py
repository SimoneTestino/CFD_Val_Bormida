"""Build a diagnostic in scratch, using a local unmodified OpenFOAM v2512 installation."""
from pathlib import Path
import argparse
import hashlib
import os
import shutil
import subprocess

ROOT=Path(__file__).resolve().parents[1]
SHA="f65df3bc307ccefbe2fd49602f94a5cf413f9123073b4f634ad224ab53c3b8e3"

def one(s,a,b):
    if s.count(a)!=1:raise RuntimeError("Unexpected upstream source layout")
    return s.replace(a,b)

def build(work):
    src=Path(os.environ["WM_PROJECT_DIR"])/"applications/solvers/heatTransfer/buoyantPimpleFoam"
    raw=(src/"buoyantPimpleFoam.C").read_bytes()
    if hashlib.sha256(raw).hexdigest()!=SHA:raise RuntimeError("Requires the verified v2512 base")
    dest=work.resolve()/"solver"
    if dest==src or dest.is_relative_to(ROOT):raise ValueError("Use a separate scratch directory")
    (dest/"Make").mkdir(parents=True,exist_ok=True)
    s=one(raw.decode(),'#include "createRhoUfIfPresent.H"','#include "createRhoUfIfPresent.H"\n    #include "createTag.H"')
    s=one(s,'        runTime.write();','        #include "advanceTag.H"\n        runTime.write();')
    (dest/"weakJetFoam.C").write_text(s)
    for h in list(src.glob('*.H'))+list((ROOT/"solver").glob("*.H")):shutil.copyfile(h,dest/h.name)
    files="weakJetFoam.C\n\nEXE = $(FOAM_USER_APPBIN)/weakJetFoam\n"
    options=one((src/"Make/options").read_text(),"-I../../compressible/","-I$(WM_PROJECT_DIR)/applications/solvers/compressible/")
    (dest/"Make/files").write_text(files)
    (dest/"Make/options").write_text(options)
    with (dest/"build.log").open("wb") as stream:
        subprocess.run(["wmake"],cwd=dest,stdout=stream,stderr=subprocess.STDOUT,check=True)
    print("Built weakJetFoam",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    build(p.parse_args().work)
