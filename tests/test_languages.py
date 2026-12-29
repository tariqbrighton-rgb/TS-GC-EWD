"""Compares the Python and the browser version with the MATLAB results in reference.json.

    python tests/test_languages.py              Python against MATLAB
    python tests/test_languages.py --browser    also the browser version (needs Microsoft Edge or Google Chrome, and the
                                                file docs/assets/js/algorithm.js of the project website)
    python tests/test_languages.py --mutate     proves that the tests notice a wrong scaling rule
"""
import json, os, shutil, subprocess, sys, tempfile
from pathlib import Path
import numpy as np, scipy.io as sio
here = Path(__file__).resolve().parent
sys.path.insert(0, str(next(p for p in (here.parent / "python",) if p.exists())))
from tsgcewd import TSGCEWD, ModeCSPClassifier  # noqa: E402
I, REF, TOL = sio.loadmat(here / "inputs.mat"), json.loads((here / "reference.json").read_text(encoding="utf-8")), 1e-6
bad = []
def check(name, ok, note=""):
    print(("PASS " if ok else "FAIL ") + name + (": " + note if note else ""))
    if not ok: bad.append(name)
lst = lambda v: v if isinstance(v, list) else [v]
far = lambda a, b: float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float)))) if len(lst(a)) == len(lst(b)) else np.inf
SRC = {"persistent": "SVMB-CS-PMD-persistent"}
swap = "--mutate" in sys.argv
def python():
    e = []
    for r in REF["learner"]:
        s = r["scaling"] if not swap else {"relative": "minmax", "minmax": "relative"}[r["scaling"]]
        m = TSGCEWD(100, max_modes=r["maxModes"], scaling=s).fit(I["P"][r["case"]])
        ok = m.n_modes_ == r["K"] and m.fallback_ == r["fallback"] and r["source"].endswith(m.source_)
        d = max(far(m.centres_.tolist(), r["centres"]), far(m.boundaries_.tolist(), r["boundaries"]), far(m.evidence_["consensus"].tolist(), r["consensus"])) if ok else np.inf
        e.append(d)
        if d > TOL: check(f"Python learner, {r['name']}, {r['scaling']}, at most {r['maxModes']} modes", False, f"K {m.n_modes_} and {r['K']}, fallback {m.fallback_} and {r['fallback']}")
    check(f"Python learner, {len(e)} cases", max(e) <= TOL, f"largest difference {max(e):.1e}")
    y = I["y"].ravel().astype(int)
    for r in REF["decoder"]:
        n = r["ntrain"]; m = TSGCEWD(100).fit(I["D"][:n]); A, B = m.transform(I["D"][:n]), m.transform(I["D"][40:]); c = ModeCSPClassifier().fit(A, y[:n])
        same = int((c.predict(B) == np.array(r["predictions"])).sum()); d = max(far(c._features(A)[0].tolist(), r["Ftrain1"]), far(c._features(B)[0].tolist(), r["Ftest1"]))
        check(f"Python decoder, {n} training trials", same == 30 and d <= TOL and c.keep_.tolist() == lst(r["keep"]), f"{same} of 30 decisions equal, {len(c.keep_)} of {r['features']} features used, largest feature difference {d:.1e}")
    for name, f in (("missing values are refused", lambda: TSGCEWD(100).fit(np.where(np.arange(300) == 5, np.nan, I["P"][0]))), ("a single class is refused", lambda: ModeCSPClassifier().fit(A, np.ones(len(A[0]))))):
        try: f(); check("Python, " + name, False)
        except ValueError: check("Python, " + name, True)
    P0 = I["P"][1]
    for name, word, f in (("a sampling rate of 60 Hz is refused", "sampling rate", lambda: TSGCEWD(60).fit(P0)), ("a sampling rate of 80 Hz is refused", "sampling rate", lambda: TSGCEWD(80).fit(P0)),
                          ("constant signals are refused", "constant", lambda: TSGCEWD(100).fit(np.zeros((20, 7, 300)))), ("a single trial is refused", "two trials", lambda: TSGCEWD(100).fit(P0[:1])),
                          ("a decoder without a varying feature is refused", "No feature", lambda: ModeCSPClassifier().fit(np.zeros((2, 40, 7, 300)), y[:40]))):
        try: f(); check("Python, " + name, False)
        except ValueError as x: check("Python, " + name, word in str(x))
    for fs in (80.5, 100, 128, 160, 250, 256, 500, 512, 1000):
        b = TSGCEWD(fs).fit(P0).boundaries_; e = bool((np.diff(b) > 0).all() and b[-1] <= fs / 2 + 1e-9)
        if not e: check(f"Python, boundaries at {fs} Hz", False, str(b))
    check("Python, boundaries increase and stay below half the sampling rate for nine rates", e)
    m = TSGCEWD(100).fit(I["D"][:40]); A, B = m.transform(I["D"][:40]), m.transform(I["D"][40:]); zero = lambda M: np.concatenate([M, np.zeros((1,) + M.shape[1:])])
    r = REF["constant"]; c = ModeCSPClassifier().fit(zero(A), y[:40]); check("Python, a mode without signal is left out as in MATLAB", c.predict(zero(B)).tolist() == r["predictions"] and c.keep_.tolist() == lst(r["keep"]), f"{len(c.keep_)} of {r['features']} features used")
    B2 = B.copy(); B2[0, 0] = np.nan; check("Python, a missing test value gets the training mean", np.isfinite(ModeCSPClassifier().fit(A, y[:40]).score(B2)).all())
PAGE = """<!doctype html><meta charset=utf-8><pre id=o>running</pre><script src=algorithm.js></script><script src=data.js></script><script>
const out=[],T=TSGCEWD,L=v=>Array.isArray(v)?v:[v],far=(a,b)=>{a=L(a);b=L(b);return a.length===b.length?Math.max(...a.map((v,i)=>Math.abs(v-b[i]))):Infinity},cube=(a,[r,c,n])=>Array.from({length:r},(_,i)=>Array.from({length:c},(_,j)=>a.slice((i*c+j)*n,(i*c+j+1)*n)));
const say=(n,ok,t)=>out.push((ok?'PASS ':'FAIL ')+n+(t?': '+t:''));
try{const E=[];for(const r of REF.learner){const m=T.fit(P[r.case],100,r.maxModes,SWAP?{relative:'minmax',minmax:'relative'}[r.scaling]:r.scaling),ok=m.centres.length===r.K&&m.fallback===r.fallback&&r.source.endsWith(m.source),d=ok?Math.max(far(m.centres,r.centres),far(m.boundaries,r.boundaries),far(m.evidence.consensus,r.consensus)):Infinity;E.push(d);if(d>1e-6)say('Browser learner, '+r.name+', '+r.scaling+', at most '+r.maxModes+' modes',false,'K '+m.centres.length+' and '+r.K+', fallback '+m.fallback+' and '+r.fallback)}
say('Browser learner, '+E.length+' cases',Math.max(...E)<=1e-6,'largest difference '+Math.max(...E).toExponential(1));
for(const r of REF.decoder){const n=r.ntrain,A=D.slice(0,n),B=D.slice(40),m=T.fit(A,100,10),a=T.decompose(A,100,m.boundaries),b=T.decompose(B,100,m.boundaries),c=T.train(a,y.slice(0,n)),q=T.standard(c,b),p=T.predict(c,q),same=p.filter((v,i)=>v===r.predictions[i]).length,raw=T.standard(c,a)[0].map((v,j)=>v*c.sd[j]+c.mu[j]),d=far(raw,r.Ftrain1);say('Browser decoder, '+n+' training trials',same===30&&d<=1e-6&&far(c.keep,r.keep)===0,same+' of 30 decisions equal, '+c.keep.length+' of '+r.features+' features used, largest feature difference '+d.toExponential(1))}
const refuse=(n,f)=>{try{f();say('Browser, '+n,false)}catch(e){say('Browser, '+n,/missing values|two classes/.test(e.message))}};refuse('missing values are refused',()=>T.fit([[[1,NaN,2]]],100,10));refuse('a single class is refused',()=>T.train([[[[1,2,3]]]],[1]));
const stop=(n,w,f)=>{try{f();say('Browser, '+n,false)}catch(e){say('Browser, '+n,e.message.includes(w),e.message)}},Z=(r)=>Array.from({length:r},()=>Array.from({length:7},()=>new Array(300).fill(0)));
stop('a sampling rate of 60 Hz is refused','sampling rate',()=>T.fit(P[1],60,10));stop('constant signals are refused','constant',()=>T.fit(Z(20),100,10));stop('a single trial is refused','two trials',()=>T.fit(P[1].slice(0,1),100,10));stop('a decoder without a varying feature is refused','No feature',()=>T.train([Z(40),Z(40)],y.slice(0,40)));
{const r=REF.constant,A=D.slice(0,40),B=D.slice(40),m=T.fit(A,100,10),a=T.decompose(A,100,m.boundaries).concat([Z(40)]),b=T.decompose(B,100,m.boundaries).concat([Z(30)]),c=T.train(a,y.slice(0,40)),p=T.predict(c,T.standard(c,b));say('Browser, a mode without signal is left out as in MATLAB',far(p,r.predictions)===0&&far(c.keep,r.keep)===0,c.keep.length+' of '+r.features+' features used')}
}catch(e){out.push('FAIL browser error: '+e.message)}
document.getElementById('o').textContent=out.join('\\n');</script>"""
def browser():
    exe = next((p for p in (r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe", r"C:\Program Files\Google\Chrome\Application\chrome.exe", shutil.which("google-chrome"), shutil.which("chromium"), shutil.which("microsoft-edge")) if p and os.path.exists(p)), None)
    if not exe: return check("Browser", False, "no browser found")
    js = next((p for p in (here.parent / "docs/assets/js/algorithm.js", here.parent / "js/algorithm.js") if p.exists()), None)
    if not js: return print("SKIP Browser: docs/assets/js/algorithm.js is not in this copy of the repository")
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as t:
        shutil.copy(js, t); f = lambda a: json.dumps(np.asarray(a).round(4).tolist())
        Path(t, "data.js").write_text(f"const REF={json.dumps(REF)},P={f(I['P'])},D={f(I['D'])},y={json.dumps(I['y'].ravel().astype(int).tolist())},SWAP={str(swap).lower()};", encoding="utf-8"); Path(t, "i.html").write_text(PAGE, encoding="utf-8")
        o = subprocess.run([exe, "--headless=new", "--disable-gpu", "--no-first-run", f"--user-data-dir={t}/p", "--virtual-time-budget=60000", "--dump-dom", Path(t, "i.html").as_uri()], capture_output=True, text=True, encoding="utf-8", timeout=100).stdout
    x = o.split("<pre id=\"o\">")[-1].split("</pre>")[0].strip()
    for line in x.splitlines() or ["FAIL browser gave no result"]: print(line); bad.extend([line] if not line.startswith("PASS") else [])
python()
if "--browser" in sys.argv: browser()
print("ALL EQUAL" if not bad else f"{len(bad)} CHECKS FAILED"); sys.exit(bool(bad))