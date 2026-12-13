# Exact U4 from two qutrit Bell pairs: U2 on (0,2) and (1,3).
import numpy as np, itertools, math
def occupations(n):
    out=[]
    def rec(rem,k,cur):
        if k==n-1: out.append(tuple(cur+[rem])); return
        for m in range(rem+1): rec(rem-m,k+1,cur+[m])
    rec(n,0,[]); return out
def state_vector(n,U):
    occ=occupations(n); idx={o:i for i,o in enumerate(occ)}; psi=np.zeros(len(occ),dtype=complex)
    for assign in itertools.product(range(n),repeat=n):
        m=[0]*n
        for j in assign: m[j]+=1
        amp=1+0j
        for i,j in enumerate(assign): amp*=U[j,i]
        for x in m: amp*=np.sqrt(math.factorial(x))
        psi[idx[tuple(m)]]+=amp
    return psi,occ
def rho_A(n,U,MA=2):
    psi,occ=state_vector(n,U); groups={}
    for o,a in zip(occ,psi): groups.setdefault(tuple(o[:MA]),[]).append((o[MA:],a))
    alist=sorted(groups.keys()); vecs={}
    for aa,vals in groups.items():
        rlist=sorted(set(r for r,a in vals)); ridx={r:i for i,r in enumerate(rlist)}
        v=np.zeros(len(rlist),dtype=complex)
        for r,a in vals: v[ridx[r]]+=a
        vecs[aa]=(rlist,v)
    rho=np.zeros((len(alist),len(alist)),dtype=complex)
    for i,a1 in enumerate(alist):
        r1,v1=vecs[a1]; d1={r:x for r,x in zip(r1,v1)}
        for j,a2 in enumerate(alist):
            r2,v2=vecs[a2]; d2={r:x for r,x in zip(r2,v2)}
            ks=set(d1)&set(d2); rho[i,j]=sum(d1[t]*np.conj(d2[t]) for t in ks)
    return rho
theta=0.5*math.acos(1/math.sqrt(3))
c=math.cos(theta); s=math.sin(theta)
U2=np.array([[c,-s],[s,c]])
U=np.eye(4)
U[np.ix_([0,2],[0,2])]=U2
U[np.ix_([1,3],[1,3])]=U2
print("U4=\n",np.round(U,10))
rho=rho_A(4,U); ev=np.linalg.eigvalsh(rho); ev=ev[ev>1e-12]
print("eigs",ev,"entropy",-np.sum(ev*np.log2(ev)),"log2 9",np.log2(9))
# verify U2 on |11> -> qutrit Bell with rho=I/3
# build 2-mode state with U2
occ=occupations(2); idx={o:i for i,o in enumerate(occ)}; psi=np.zeros(3,dtype=complex)
for assign in itertools.product(range(2),repeat=2):
    m=[0,0]
    for j in assign: m[j]+=1
    amp=1+0j
    for i,j in enumerate(assign): amp*=U2[j,i]
    for x in m: amp*=np.sqrt(math.factorial(x))
    psi[idx[tuple(m)]]+=amp
print("U2 state psi",psi,"norm",np.sum(np.abs(psi)**2))
