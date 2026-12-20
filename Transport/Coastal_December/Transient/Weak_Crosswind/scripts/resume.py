"""Resume a previously inspected interrupted weak-jet run from a saved OpenFOAM time.

Preserve prior logs and observations. Concatenate only completed intervals, with
no overlap, no interpolation and no duplicate time step. A separate ledger
reports the common portion on both sides of the restart.
"""
from pathlib import Path
import argparse
import re
import shutil
import numpy as np
from trial import BASE,command,read,require,save,sha

def read_rows(path):
    with open(path) as f:
        header = f.readline()+f.readline()
        rows = f.readlines()
    if rows and (not rows[-1].endswith('\n') or len(rows[-1].split()) != 71):
        rows = rows[:-1]
    require(rows and all(len(r.split())==71 for r in rows),"Truncated samples")
    a=np.loadtxt(rows)
    require(a.ndim==2 and np.isfinite(a).all() and (np.diff(a[:,0])>0).all(),"Sample order")
    return header,rows,a

def run(d,target):
    conf=read(d/"identity.json")
    require(not (d/"completed.json").exists(), "Already completed")
    for k,h in conf["files"].items():require(sha(d/k)==h,k)
    for k,h in conf["solver"].items():require(sha(BASE/"solver"/k)==h,k)
    cp=d/target
    older=d/("recovery-"+target)
    require(not older.exists(),"Already attempted this time")
    t=float(target)
    require(t>0 and t==max(float(x.name)for x in d.iterdir() if x.is_dir() and x.name.replace('.','',1).isdigit()),"Latest time")
    files=("T","p","p_rgh","U","phi","epsilon","nut","k","alphat","tag","uniform/time")
    require(all((cp/q).is_file() and (cp/q).stat().st_size>100 for q in files),"Missing saved field")
    log=d/"log.weakJetFoam"
    raw=d/"tagSeries-0.dat"
    a,aa,x=read_rows(raw)
    index=int(re.search(r'\bindex\s+(\d+);',(cp/"uniform/time").read_text())[1])
    require(abs(x[index-1,0]-t)<1e-8 and x[-1,0]>=t,"Cut outside available samples")
    require(np.max(np.abs(np.diff(x[:,0],prepend=0)-x[:,1]))<1e-8,"Prior step continuity")
    require(shutil.disk_usage(d).free>5000*1024**2,"Disk reserve")
    older.mkdir()
    for p in (log,raw):
        shutil.copyfile(p,older/p.name)
        require(sha(p)==sha(older/p.name), "Preservation")
    receipt=dict(checkpoint_s=t,end_s=conf["end_s"],fields={f:sha(cp/f) for f in files},
                 prior_log=sha(log),prior_series=sha(raw),steps=index,prior_end_s=x[-1,0])
    save(older/"source.json",receipt)
    print("Recovering",d.name,receipt["checkpoint_s"],"of",conf["end_s"],flush=True)
    suffix=".after-"+target
    new=command(d,"weakJetFoam",suffix=suffix)
    require(new.read_text().rstrip().endswith("End"),"Restart failed")
    out=d/("tagSeries-"+target+".dat")
    b,bb,y=read_rows(out)
    require(a==b and abs(y[-1,0]-conf['end_s'])<1e-7,"Geometry or endpoint mismatch")
    require(np.max(np.abs(np.diff(y[:,0],prepend=t)-y[:,1]))<1e-8,"Continuity")
    both=np.vstack((x[:index],y))
    require(np.max(np.abs(np.diff(both[:,0],prepend=0)-both[:,1]))<1e-8,"Combined timeline")
    # Compare overlapping observations at existing times for diagnostic purposes.
    use=y[:,0]<=x[-1,0]
    dif={}
    if use.sum()>0:
        for i,k in ((2,"inventory"),(3,"upstream"),(4,"mouth")):
            pred=np.interp(y[use,0],x[:,0],x[:,i])
            dif[k]=dict(maximum_absolute=float(np.abs(y[use,i]-pred).max()),reference_mean=float(pred.mean()))
    receipt.update(continued_log=sha(new),continued_series=sha(out),overlap=int(use.sum()),diagnostic=dif)
    save(older/"join.json",receipt)
    joined=d/"joined.dat"
    joined.write_text(a+"".join(aa[:index])+"".join(bb))
    np.testing.assert_array_equal(read_rows(joined)[2],both)
    merged=d/"log.joined"
    with merged.open("wb") as w:
        w.write(log.read_bytes())
        w.write(("\n=== Restart from saved time "+target+" ===\n").encode())
        w.write(new.read_bytes())
    joined.replace(raw)
    merged.replace(log)
    save(d/"completed.json",dict(log=sha(log),series=sha(raw),recovery=receipt))
    print("Completed",d.name,dif,flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("project",type=Path)
    p.add_argument("work",type=Path)
    p.add_argument("--case",required=True)
    p.add_argument("--time",required=True)
    a=p.parse_args()
    require(re.fullmatch(r"[0-9.]+ms(?:-short)?",a.case),"Unknown case")
    require(re.fullmatch(r"\d+(?:\.\d+)?",a.time),"Numerical time required")
    run(a.work/a.case,a.time)
