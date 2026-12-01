"""Export ONLY active Step9 KAN patches for local exact surface replay.
Private data; never publish the exported JSON. No input changes.
"""
import argparse, hashlib, json
from pathlib import Path
from fractions import Fraction
import numpy as np

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--atlas",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    digest=sha(a.atlas)
    if digest!="c68406cacbfd657b9224a39157611194fd0e626ac4a401ca60a03e66508c4bc9":
        raise ValueError("Unexpected Step9 atlas identity; retain input and review")
    with np.load(a.atlas,allow_pickle=False) as z:
        ids=z["meso_cell_id"].astype(np.int64)
        active=z["kan_active"]
        local=z["fiber_coords"]
        res=z["kan_h_residual"]
        wi=z["kan_w_in"];wo=z["kan_w_out"];sc=z["kan_scales"]
        assert len(ids)==len(local)==len(res)==698968
        assert local.shape==(len(ids),3)
        assert wi.shape[1:]==(3,2,5) and wo.shape[1:]==(3,5)
        assert np.issubdtype(local.dtype,np.integer) and np.issubdtype(res.dtype,np.integer)
        assert wi.dtype==np.int16 and wo.dtype==np.int16
        patches=[]
        for j in np.flatnonzero(active):
            idx=np.flatnonzero(ids==j)
            scales=[Fraction(float(x)) for x in sc[j]]
            assert len(scales)==3 and all(x>0 for x in scales)
            patches.append({"patch":int(j),"scale":[[str(x.numerator),str(x.denominator)] for x in scales],
              "inner":wi[j].tolist(),"outer":wo[j].tolist(),
              "observations":[[int(local[i,0]),int(local[i,1]),int(local[i,2]),int(res[i])] for i in idx]})
    assert len(patches)==56 and sum(len(p["observations"]) for p in patches)==12713
    with a.out.open("x",encoding="utf-8") as f:
        json.dump({"schema":"ARGON_STEP14_PRIVATE_KAN_V1","atlas_sha256":digest,"patches":patches},f,separators=(",",":"))
    print("PRIVATE KAN export:",a.out,"SHA256:",sha(a.out))
if __name__=="__main__": main()
