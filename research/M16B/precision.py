"""Additional independent precision stress and bolometric checks."""
from experiment import *

def exact_rotation(c,s):return mp.matrix([[c,-s],[s,c]])
def exact_comp(a,b,c,s):
    h=mp.sqrt((c*mp.sinh((a+b)/2))**2+(s*mp.sinh((a-b)/2))**2)
    e=2*mp.asinh(h)
    if e==0:return exact_rotation(c,s),e,mp.eye(2)
    xL=c*c*mp.sinh(a+b)+s*s*mp.sinh(b-a);yL=2*c*s*mp.sinh(a)
    xR=c*c*mp.sinh(a+b)+s*s*mp.sinh(a-b);yR=-2*c*s*mp.sinh(b)
    l=mp.atan2(yL,xL)/2;r=mp.atan2(yR,xR)/2
    return exact_rotation(mp.cos(l),mp.sin(l)),e,exact_rotation(mp.cos(r),mp.sin(r))

def test():
    rows=[]
    for a,b,cstr in [(20,20,'0.6'),(100,100,'0.6'),(300,300,'0.6'),(300,300,'5e-10'),(300,300,'1e-130'),(300,300,'0')]:
        with mp.workdps(420):
            A,B=mp.mpf(a),mp.mpf(b);c=mp.mpf(cstr);s=mp.sqrt(1-c*c)
            U=exact_rotation(mp.mpf(3)/5,mp.mpf(4)/5);V=exact_rotation(mp.mpf(5)/13,mp.mpf(12)/13)
            W=exact_rotation(c,s);ref=U*D(B)*W*D(A)*V.T
            v=mp.matrix([mp.mpc(1,2),mp.mpc(3,-1)])
            # Evaluate original factor chain and its reverse, not a rounded KAK.
            y=U*(D(B)*(W*(D(A)*(V.T*v))))
            z=V*(D(-A)*(W.T*(D(-B)*(U.T*y))))
            row=dict(a=a,b=b,c=cstr,chain_roundtrip_420=st(norm(z-v)/norm(v)))
            for digits in [100,420]:
                with mp.workdps(digits):
                    cc=mp.mpf(cstr);ss=mp.sqrt(1-cc*cc);L,e,R=exact_comp(mp.mpf(a),mp.mpf(b),cc,ss)
                    # Materialize candidate at chosen precision; compare at high precision below.
                    UU=exact_rotation(mp.mpf(3)/5,mp.mpf(4)/5);VV=exact_rotation(mp.mpf(5)/13,mp.mpf(12)/13)
                    rec=UU*L*D(e)*R.T*VV.T
                row[f'forward_{digits}']=st(norm(rec-ref)/norm(ref))
                row[f'inverse_sensitive_{digits}']=st(norm(ref**-1*rec-mp.eye(2)))
            rows.append(row)
    # Bolometric frequency integration for same finite rest Gaussian slab as experiment.py.
    def intensity(nu):
        tau=.7/(1+nu*nu)*m.sqrt(2*m.pi)*m.erf(3/m.sqrt(2))
        return nu*nu*np.exp(-nu)*(-m.expm1(-tau))
    bol=quad(intensity,0,np.inf,epsabs=1e-13,epsrel=1e-12)[0];bolrows=[]
    for d in [.01,.1,1,5,100]:
        obs=quad(lambda nu:d**3*intensity(nu/d),0,np.inf,epsabs=1e-13*max(d**4,1e-10),epsrel=1e-11)[0]
        bolrows.append(dict(D=d,relative_error=abs(obs-d**4*bol)/(d**4*bol)))
    return dict(precision_cases=rows,bolometric=bolrows)
if __name__=='__main__':
    r=test();(ROOT/'precision_results.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
