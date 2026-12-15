import numpy as np, itertools, math, time, os

def occupations_dim(d, t):
    out=[]
    def rec(rem,k,cur):
        if k==d-1: out.append(tuple(cur+[rem])); return
        for m in range(rem+1): rec(rem-m,k+1,cur+[m])
    rec(t,0,[]); return sorted(out)

def build_full(n):
    occ_by_t=[occupations_dim(n,t) for t in range(n+1)]
    idx_by_t=[{o:i for i,o in enumerate(x)} for x in occ_by_t]
    return occ_by_t, idx_by_t

def transitions(n, occ_by_t, idx_by_t):
    trans=[]
    for t in range(n):
        step=[]
        for i in range(n):
            next_idx=np.zeros(len(occ_by_t[t]),dtype=np.int32)
            fac=np.zeros(len(occ_by_t[t]))
            for s,o in enumerate(occ_by_t[t]):
                o2=list(o); o2[i]+=1; o2=tuple(o2)
                next_idx[s]=idx_by_t[t+1][o2]
                fac[s]=math.sqrt(o[i]+1)
            step.append((next_idx,fac))
        trans.append(step)
    return trans

class Model:
    def __init__(self,n,q):
        self.n=n; self.q=q
        self.occ_by_t,self.idx_by_t=build_full(n)
        self.trans=transitions(n,self.occ_by_t,self.idx_by_t)
        self.MA=q; self.MB=q; self.H=n-2*q
        self.groups=[]
        self.full_index={o:i for i,o in enumerate(self.occ_by_t[n])}
        self.occA=[occupations_dim(q,k) for k in range(n+1)]
        self.occB=[occupations_dim(q,k) for k in range(n+1)]
        for h in range(n+1):
            m=n-h
            if self.H==0 and h!=0: continue
            if self.H==1: hocc=(h,)
            elif self.H==0: hocc=()
            else: raise NotImplementedError
            blocks=[]
            for k in range(m+1):
                Aocc=self.occA[k]
                Bocc=self.occB[m-k]
                rows=[]; cols=[]; full=[]
                for ai,a in enumerate(Aocc):
                    for bi,b in enumerate(Bocc):
                        fullo=a+b+hocc
                        if fullo in self.full_index:
                            rows.append(ai); cols.append(bi); full.append(self.full_index[fullo])
                blocks.append((k,np.array(rows,dtype=np.int32),np.array(cols,dtype=np.int32),np.array(full,dtype=np.int32),len(Aocc),len(Bocc)))
            self.groups.append((h,blocks))
    def state(self,U):
        n=self.n
        psi=np.array([1.0+0j])
        for j in range(n):
            t=j
            nxt=np.zeros(len(self.occ_by_t[t+1]),dtype=complex)
            for i in range(n):
                ni,fac=self.trans[t][i]
                nxt[ni]+=psi*fac*U[i,j]
            psi=nxt
        nrm=np.sum(np.abs(psi)**2)
        if abs(nrm-1)>1e-10: psi=psi/np.sqrt(nrm)
        return psi
    def avgS(self,U,ret_blocks=False):
        psi=self.state(U)
        total=0.0; dbg=[]
        for h,blocks in self.groups:
            wh=0.0; Sh=0.0; bl=[]
            for k,ri,ci,fi,na,nb in blocks:
                M=np.zeros((na,nb),dtype=complex)
                if len(fi): M[ri,ci]=psi[fi]
                w=np.sum(np.abs(M)**2)
                if w<1e-18:
                    bl.append((k,0.0,[])); continue
                sv=np.linalg.svd(M,compute_uv=False)
                lam=sv**2
                lam=lam[lam>1e-14]
                cond=-np.sum((lam/w)*np.log2(lam/w))
                wh+=w; Sh+=w*cond - w*np.log2(w)
                bl.append((k,w,lam,cond))
            if wh>0: Sh += wh*np.log2(wh)
            total+=Sh
            if ret_blocks: dbg.append((h,wh,Sh/wh if wh>0 else 0.0,bl))
        if ret_blocks: return total,dbg
        return total

if __name__=='__main__':
    n=6;q=3
    m=Model(n,q)
    base=os.getcwd()
    for name in ['U6_best_4804.npy','counterexample_U6.npy','U6_Fbest.npy']:
        U=np.load(os.path.join(base,name))
        t0=time.time(); S=m.avgS(U); print(name,'S',S,'time',time.time()-t0)
    U=np.load(os.path.join(base,'U6_best_4804.npy'))
    t0=time.time()
    for _ in range(100): m.avgS(U)
    print('100 fast evals',time.time()-t0)