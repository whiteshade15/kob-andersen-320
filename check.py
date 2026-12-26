"""Independent check: full lattice sum over all periodic images, forces, stress.
Usage: python3 check.py KA_320.txt [mp]   (needs numpy; mp: energy recomputed with mpmath, 30 digits)"""
import sys, itertools, math
import numpy as np
SIG={'AA':1.0,'AB':.8,'BB':.88}; EPS={'AA':1.0,'AB':1.5,'BB':.5}
L=open(sys.argv[1]).read().split('\n'); N=int(L[0].split()[0])
h=np.array([[float(x) for x in l.split()] for l in L[1:4]])
rows=[l.split() for l in L[4:4+N]]; t=np.array([r[0] for r in rows]); r=np.array([[float(x) for x in q[1:]] for q in rows])
nA,nB=(t=='A').sum(),(t=='B').sum(); assert len(rows)==N and nA==4*nB
vol=abs(np.linalg.det(h)); H=[vol/np.linalg.norm(np.cross(h[(k+1)%3],h[(k+2)%3])) for k in range(3)]
f=r@np.linalg.inv(h); f-=np.floor(f); r=f@h
im=[range(-int(math.ceil(2.5/x))-1,int(math.ceil(2.5/x))+2) for x in H]
E=0.; F=np.zeros((N,3)); W=np.zeros((3,3)); dmin=9; pairs=[]
isB=t=='B'
for n in itertools.product(*im):
    s=np.array(n)@h
    for a in range(0,N,500):
        d=r[None,:,:]+s-r[a:a+500,None,:]; d2=(d**2).sum(2)
        I,J=np.nonzero((d2<6.25)&(d2>1e-12))
        for lab,sel in (('AA',~isB[a+I]&~isB[J]),('AB',isB[a+I]!=isB[J]),('BB',isB[a+I]&isB[J])):
            i,j=I[sel],J[sel]; q=d2[i,j]; k=q<(2.5*SIG[lab])**2; i,j,q=i[k],j[k],q[k]
            if not len(q): continue
            v=d[i,j]; sg,ep=SIG[lab],EPS[lab]; rc=2.5*sg; u=(sg*sg/q)**3; c=(sg/rc)**6
            E+=.5*np.sum(4*ep*(u*u-u)+4*ep*(6*c*c-3*c)*q/rc**2-4*ep*(7*c*c-4*c))
            g=(4*ep*(-12*u*u+6*u)/q+8*ep*(6*c*c-3*c)/rc**2)[:,None]*v
            np.add.at(F,a+i,g); W+=.5*v.T@g; dmin=min(dmin,math.sqrt(q.min()))
            if 'mp' in sys.argv: pairs+=[(lab,a+x,y,n) for x,y in zip(i,j)]
print(f"{sys.argv[1].split('/')[-1]} : N={N} (A={nA}, B={nB}) E/N={E/N:.10f} max force={abs(F).max():.1e} max stress={abs(W/vol).max():.1e} min distance={dmin:.4f} density={N/vol:.5f}")
if 'mp' in sys.argv:
    from mpmath import mp, mpf
    mp.dps=30; R=[[mpf(x) for x in q[1:]] for q in rows]; Hm=[[mpf(x) for x in l.split()] for l in L[1:4]]
    fl=np.floor(np.array([[float(x) for x in q[1:]] for q in rows])@np.linalg.inv(h)).astype(int)
    S={k:mpf(str(v)) for k,v in SIG.items()}; Ep={k:mpf(str(v)) for k,v in EPS.items()}; T=mpf(0); c=mpf('0.4')**6
    for lab,i,j,n in pairs:
        m=[int(n[k])-int(fl[j][k])+int(fl[i][k]) for k in range(3)]
        q=sum((R[j][x]-R[i][x]+sum(m[k]*Hm[k][x] for k in range(3)))**2 for x in range(3))
        u=(S[lab]**2/q)**3; rc2=(mpf('2.5')*S[lab])**2; assert q<rc2
        T+=2*Ep[lab]*(u*u-u+(6*c*c-3*c)*q/rc2-(7*c*c-4*c))
    print("mpmath E/N =",mp.nstr(T/N,18))
