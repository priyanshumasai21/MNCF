#!/usr/bin/env python
"""Stress sweep: the default BSD height on synthetic inputs it was not tuned on.

Each case renders a brass, PS/LDPE or Nb3Sn phantom field, changes one thing about the
input (BSD noise, relief, AFM coverage or noise, AFM misregistration or rotation,
detector artefacts, detector saturation, weak topographic contrast, permuted quadrant
labels, stronger composition leak, pixel count), runs ``run_bsd_benchmark`` and prints
the held-out r of the default height and of plain Frankot-Chellappa, and RMSE / AFM rms.

    python tools/stress_inputs.py brass,ps_ldpe,nb3sn "" 0,1 reports/stress_inputs.json
    python tools/stress_inputs.py brass low_relief_0.3,leak_x3 0
"""
import sys, json, os, types, warnings, time
warnings.filterwarnings("ignore")
for v in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"): os.environ.setdefault(v,"1")
import numpy as np
from scipy import ndimage
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import src.synthetic as syn
import src.bsd_geometry as G
from src.data_loader import Modality

def case(fam, seed, n=160, noise_x=1.0, relief=1.0, afm_cols=1.0, reg_px=0.6, afm_noise_x=1.0,
         artefacts=(), nonlin=0.0, rot_deg=0.0, k=6.0, perm=None, leak_x=1.0):
    rng = np.random.default_rng(1000*seed + {"brass":1,"ps_ldpe":2,"nb3sn":3}[fam])
    if fam=="brass": ph,L=syn.brass_phantom(seed),20.; c=rng.uniform(-15,15,2); kw,an={"noise":0.004,"z_leak_um":2.5},0.15
    elif fam=="ps_ldpe": ph,L=syn.ps_ldpe_phantom(seed),16.; c=rng.uniform(-8,8,2); kw,an={"noise":0.02},0.5
    else:
        ph,L=syn.nb3sn_phantom(seed),20.; a=rng.uniform(-.4,.4)-np.pi/2; c=255*np.array([np.cos(a),np.sin(a)]); kw,an={"noise":0.01,"z_leak_um":1.0},0.4
    win = syn.Window(c[0]-L/2, c[1]-L/2, L, L, n, n)
    r = ph.render(win); r = dict(r); r["height_nm"] = r["height_nm"]*relief
    kw = dict(kw); kw["noise"] *= noise_x; kw["z_leak_um"] = kw.get("z_leak_um",0)*leak_x
    q = syn.render_bsd_quadrants(r, win, rng, k=k, **kw)
    if nonlin:  # detector saturation s -> s/(1+nonlin*s/mean), signals clipped at 0
        m = np.mean([v.mean() for v in q.values()])
        q = {i: np.maximum(v,0)/(1+nonlin*np.maximum(v,0)/m) for i,v in q.items()}
    if artefacts: q = syn.add_detector_artefacts(q, artefacts, seed=seed+7)
    qs = [q[i] for i in (1,2,3,4)]
    if perm: qs = [qs[i] for i in perm]
    z = r["height_nm"]
    ang = rng.uniform(0,2*np.pi); sh = reg_px*np.array([np.sin(ang),np.cos(ang)])
    za = ndimage.shift(ndimage.gaussian_filter(z,0.7), sh, order=3, mode="nearest")
    if rot_deg: za = ndimage.rotate(za, rot_deg, reshape=False, order=3, mode="nearest")
    Y,X = np.mgrid[:n,:n]; t = rng.normal(0,0.02,2)
    za = za + t[0]*X + t[1]*Y + an*afm_noise_x*rng.standard_normal(z.shape)
    if afm_cols<1: za[:, int(round(afm_cols*n)):] = np.nan
    return qs, za, win.pixel_um[0]*1e3

def stack_of(qs, za, dx_nm):
    layers = {f"BSD_Q{i+1}": a for i,a in enumerate(qs)}; layers["AFM_height"] = za
    mod = {k: Modality.BSD for k in layers if k.startswith("BSD")}; mod["AFM_height"]=Modality.AFM
    st = types.SimpleNamespace(layers=layers, units={k:None for k in layers}|{"AFM_height":"nm"},
        modality=mod, source_field={k:"f" for k in layers}, field_id="f",
        grid=types.SimpleNamespace(dx=dx_nm/1e3, dy=dx_nm/1e3))
    st.has = lambda *ns: all(n in layers for n in ns)
    st.by_modality = lambda *ms: [k for k,m in mod.items() if m in ms]
    return st

VARIANTS = {
 "base": {}, "noise_x3": {"noise_x":3}, "noise_x10": {"noise_x":10},
 "low_relief_0.3": {"relief":0.3}, "high_relief_3": {"relief":3},
 "afm_30pct": {"afm_cols":0.3}, "afm_noise_x5": {"afm_noise_x":5},
 "misreg_2px": {"reg_px":2.0}, "rot_1deg": {"rot_deg":1.0},
 "artefacts_all": {"artefacts": syn.DETECTOR_ARTEFACTS}, "saturation": {"nonlin":1.0},
 "weak_topo_k2": {"k":2.0}, "quads_permuted": {"perm":(2,0,3,1)}, "leak_x3": {"leak_x":3},
 "small_96px": {"n":96}, "large_256px": {"n":256},
}
if __name__=="__main__":
    fams = sys.argv[1].split(",") if len(sys.argv)>1 else ["brass","ps_ldpe","nb3sn"]
    vs = sys.argv[2].split(",") if len(sys.argv)>2 and sys.argv[2] else list(VARIANTS)
    seeds = [int(s) for s in sys.argv[3].split(",")] if len(sys.argv)>3 else [0,1]
    out={}
    for v in vs:
        for fam in fams:
            rs=[];fc=[];rel=[]
            for s in seeds:
                qs,za,dx = case(fam,s,**VARIANTS[v])
                bm = G.run_bsd_benchmark(stack_of(qs,za,dx))
                ho = bm.metrics.get("held_out",{})
                d = ho.get(G.DEFAULT_METHOD,{}); f = ho.get("fc",{})
                rs.append(d.get("pearson_r",np.nan)); fc.append(f.get("pearson_r",np.nan))
                rel.append((d.get("rmse_nm") or np.nan)/(d.get("afm_rms_nm") or np.nan))
            out[f"{v}|{fam}"]={"r":float(np.mean(rs)),"r_min":float(np.min(rs)),"fc":float(np.mean(fc)),"rel_rmse":float(np.mean(rel))}
            print(f"{v:16s} {fam:8s} r {np.mean(rs):.3f} (min {np.min(rs):.3f})  fc {np.mean(fc):.3f}  rmse/rms {np.mean(rel):.3f}", flush=True)
    if len(sys.argv)>4: json.dump(out, open(sys.argv[4],"w"), indent=1)
