"""Diagnostic: signed contribution of each of the three second derivative terms."""
import ast
from pathlib import Path
ROOT=Path(__file__).resolve().parent
tr=ast.parse((ROOT/'experiment.py').read_text())
cut=next(i for i,x in enumerate(tr.body) if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='NX' for t in x.targets))
exec(compile(ast.Module(body=tr.body[:cut],type_ignores=[]),'experiment.py','exec'))
r=json.loads((ROOT/'results.json').read_text()); rows=[]
for rec in r['jet_comparisons']:
 x,y=rec['x'],rec['y'];d,d1,d2=directions(x,y)
 def rhs(t,z):
  v=O+t*d-centers;v1=t*d1;v2=t*d2;qv=np.einsum('nij,nj->ni',Q,v)
  a=alpha*np.exp(-.5*np.einsum('ni,ni->n',v,qv));l1=-qv@v1;l2=-np.einsum('i,nij,j->n',v1,Q,v1)-qv@v2;a1=a*l1;a2=a*(l1*l1+l2);A=[a.sum(),a1.sum(),a2.sum()];J=[a@source,a1@source,a2@source];T=z[:3];terms=np.stack([T[2]*J[0],2*T[1]*J[1],T[0]*J[2]])
  dT=[-sum(comb(k,i)*A[i]*T[k-i] for i in range(k+1)) for k in range(3)]
  return np.r_[dT,terms.ravel(),np.sum(abs(terms),axis=0)]
 z=np.zeros(15);z[0]=1;sol=solve_ivp(rhs,(0,10),z,rtol=1e-10,atol=1e-12,max_step=.03,method='DOP853');assert sol.success
 end=sol.y[:,-1];terms=end[3:12].reshape(3,3);signed=terms.sum(0);absolute=end[12:];expected=jet(x,y)[2,1:];rows.append(dict(x=x,y=y,terms=terms.tolist(),signed=signed.tolist(),absolute_integral=absolute.tolist(),ratio=(absolute/np.maximum(abs(signed),1e-300)).tolist(),jet_residual=float(np.max(abs(signed-expected)))))
r['signed_cancellation']=rows;(ROOT/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(rows,indent=2))
