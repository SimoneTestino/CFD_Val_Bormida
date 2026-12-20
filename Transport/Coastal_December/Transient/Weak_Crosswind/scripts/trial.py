"""Condition a steady operating point and sample transient behaviour of its plume."""
import argparse
import json
from pathlib import Path
import shutil
import sys
import re

BASE=Path(__file__).resolve().parents[1]
PARENT=BASE.parent
sys.path.insert(0,str(PARENT/"scripts"))
from stack_curve import command,sha

def require(test,reason):
    if not test:raise ValueError(reason)
def read(p):
    return json.loads(p.read_bytes())
def save(path,data):
    q=path.with_suffix(".tmp")
    q.write_text(json.dumps(data,sort_keys=True,allow_nan=False,indent=2)+"\n")
    q.replace(path)
def setup(project):
    sys.path.insert(0,str(project/"Thermal/Industrial_Crosswind/scripts"))
    import case
    return case

def condition(a,case):
    p=a.work/f"inflow-{a.speed:g}"
    control=read(PARENT/"data/nearfield"/f"coarse-800-{a.speed:g}-damped.json")
    if not p.exists():
        case.generate(p,800,True,a.speed,True)
        d=p/"system/fvSolution"
        sol=d.read_text().replace("p_rgh 0.25; rho 0.5;", "p_rgh 0.13; rho 0.28;").replace(
            "U 0.50; h 0.50; k 0.45; epsilon 0.45;", "U 0.27; h 0.34; k 0.32; epsilon 0.32;")
        d.write_text(sol)
        command(p,"blockMesh")
        check=command(p,"checkMesh").read_text()
        require("Mesh OK." in check and int(re.search(r"cells:\s+(\d+)",check)[1])==control['cells'],"Original mesh")
        command(p,"postProcess","-func","writeCellCentres","-time","0")
        case.initialise(p)
    require(control["geometry"]==read(p/"geometry.json"),"Geometry mismatch")
    for name,digest in control["input_files"].items():
        require(sha(p/name)==digest,"Coarse flow input changed "+name)
    if not (p/"800/T").is_file():
        print("Initial flow",a.speed,flush=True)
        command(p,"buoyantSimpleFoam")
    ref=next(r for r in control["records"] if r["iteration"]==800)
    for name,digest in ref['carrier_sha256'].items():
        require(sha(p/"800"/name)==digest,"Carrier changed "+name)
    return p

def label(speed,half,pilot):
    return f"{speed:g}ms"+("-short" if half else "")+("-pilot" if pilot else "")

def init(a,case,d,initial):
    d.mkdir(exist_ok=False)
    shutil.copytree(initial/"constant",d/"constant")
    shutil.copytree(initial/"system",d/"system")
    (d/"0").mkdir()
    for f in ("T","U","phi","epsilon","k","nut","alphat","p","p_rgh"):
        src=initial/"800"/f
        (d/"0"/f).write_bytes(re.sub(rb'location\s+"800";',b'location "0";',src.read_bytes(),count=1))
    case.write(d,"0","tag","""dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField
{
 inlet { type fixedValue; value uniform 0; }
 mouth { type fixedValue; value uniform 1; }
 outlet { type inletOutlet; inletValue uniform 0; value uniform 0; }
 walls { type zeroGradient; }
 symmetrySides { type zeroGradient; }
 top { type zeroGradient; }
}""","volScalarField")
    case.write(d,"constant","dynamicMeshDict","dynamicFvMesh staticFvMesh;")
    schemes=(initial/"system/fvSchemes").read_text()
    schemes=schemes.replace("default steadyState;","default Euler;").replace("bounded Gauss upwind","Gauss upwind")
    schemes=schemes.replace("div(phi,U)","div(phi,tag) Gauss upwind; div(phi,U)")
    (d/"system/fvSchemes").write_text(schemes)
    case.write(d,"system","fvSolution",r"""solvers
{
    rho { solver diagonal; }
    rhoFinal { solver diagonal; }
    p_rgh { solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.025; }
    p_rghFinal { $p_rgh; relTol 0; }
    "(U|h|k|epsilon|UFinal|hFinal|kFinal|epsilonFinal)"
    { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.01; }
    tag { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0.001; }
}
PIMPLE
{
    nOuterCorrectors 1;
    nCorrectors 2;
    nNonOrthogonalCorrectors 1;
    momentumPredictor yes;
    correctPhi no;
}""")
    transit=150./a.speed
    stride=1. if a.pilot else transit
    end=2. if a.pilot else 7*transit
    dt=.1 if a.half else .2
    co=.45 if a.half else .9
    case.write(d,"system","controlDict",f"""application weakJetFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime {end:g};
adjustTimeStep yes; deltaT 0.02; maxCo {co:g}; maxDeltaT {dt:g};
writeControl adjustableRunTime; writeInterval {stride:g}; purgeWrite 2;
writeFormat binary; writePrecision 13; timeFormat general; timePrecision 13;
writeCompression off; runTimeModifiable no;""")
    inputs={str(p.relative_to(d)):sha(p) for name in ("0","system","constant") for p in (d/name).iterdir()if p.is_file()}
    save(d/"identity.json",dict(air_m_s=a.speed,max_Co=co,max_dt_s=dt,transit_s=transit,end_s=end,period_s=stride,
        pilot=a.pilot,files=inputs,solver={p.name:sha(p)for p in (BASE/'solver').glob('*.H')}))

def execute(a):
    require(shutil.disk_usage(a.work).free>5000*1024**2,"Solver disk reserve")
    case=setup(a.project)
    d=a.work/label(a.speed,a.half,a.pilot)
    if not d.exists():init(a,case,d,condition(a,case))
    checks=read(d/"identity.json")
    for name,h in checks['files'].items():require(sha(d/name)==h,"Trial input changed "+name)
    for name,h in checks['solver'].items():require(sha(BASE/'solver'/name)==h,"Solver source changed "+name)
    if not (d/"completed.json").exists():
        logs=list(d.glob("log.weakJetFoam*"))
        current=max([float(q.name)for q in d.iterdir()if q.is_dir()and q.name.replace('.','',1).isdigit()])
        require(current==0 and not logs,"Review existing incomplete run before resuming")
        print("Transient",d.name,checks['end_s'],flush=True)
        log=command(d,"weakJetFoam")
        require(log.read_text().rstrip().endswith("End"),"No solver end")
        series=d/"tagSeries-0.dat"
        require(abs(float(series.read_text().splitlines()[-1].split()[0])-checks['end_s'])<1.e-6,"Incomplete sampling")
        save(d/"completed.json",dict(log=sha(log),series=sha(series)))
    print("Completed",d.name,flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("project",type=Path)
    p.add_argument("work",type=Path)
    p.add_argument("--speed",type=float,choices=(1.5,2.,3.),default=2.)
    p.add_argument("--pilot",action="store_true")
    p.add_argument("--half",action="store_true")
    execute(p.parse_args())
