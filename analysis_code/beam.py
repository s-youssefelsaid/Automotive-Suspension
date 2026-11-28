import numpy as np
D,d=26.9,20.5; A=np.pi/4*(D**2-d**2); I=np.pi/64*(D**4-d**4); Jt=2*I; E=210000.0; nu=0.3; G=E/2/(1+nu)
def kloc(L,A=A,I=I,J=Jt,E=E,G=G):
    k=np.zeros((12,12));a=E*A/L;t=G*J/L
    k[0,0]=k[6,6]=a;k[0,6]=k[6,0]=-a;k[3,3]=k[9,9]=t;k[3,9]=k[9,3]=-t
    for (v,th,s) in ((1,5,1),(2,4,-1)):
        c1=12*E*I/L**3;c2=6*E*I/L**2;c3=4*E*I/L;c4=2*E*I/L
        idx=[v,th,v+6,th+6]
        m=np.array([[c1,s*c2,-c1,s*c2],[s*c2,c3,-s*c2,c4],[-c1,-s*c2,c1,-s*c2],[s*c2,c4,-s*c2,c3]])
        for i in range(4):
            for j in range(4): k[idx[i],idx[j]]+=m[i,j]
    return k
def rot(p,q):
    ex=(q-p)/np.linalg.norm(q-p); ref=np.array([0,0,1.]) if abs(ex[2])<.9 else np.array([1.,0,0])
    ey=np.cross(ref,ex);ey/=np.linalg.norm(ey);ez=np.cross(ex,ey)
    R=np.array([ex,ey,ez]);T=np.zeros((12,12))
    for i in range(4):T[3*i:3*i+3,3*i:3*i+3]=R
    return T
nodes={'J':(0,0,0),'A':(0,59.54,0),'S':(0,108.06,0),'DR':(33.1,139.45,0),'DL':(-33.1,139.45,0),'TR':(99.6,300,0),'TL':(-99.6,300,0)}
names=list(nodes);P=np.array([nodes[n] for n in names],float)
elems=[('J','A'),('A','S'),('A','DR'),('A','DL'),('DR','TR'),('DL','TL'),('DR','DL')]
def solve(F,Aeff=A,Ieff=I):
    n=len(names);K=np.zeros((6*n,6*n));store=[]
    for a,b in elems:
        i,j=names.index(a),names.index(b);L=np.linalg.norm(P[j]-P[i]);T=rot(P[i],P[j])
        kl=kloc(L,A=Aeff,I=Ieff,J=2*Ieff);kg=T.T@kl@T
        idx=list(range(6*i,6*i+6))+list(range(6*j,6*j+6));K[np.ix_(idx,idx)]+=kg;store.append((i,j,L,T,kl,idx))
    f=np.zeros(6*n);f[0:3]=F
    fixed=[6*names.index(t)+k for t in ('TR','TL') for k in range(6)]
    free=[k for k in range(6*n) if k not in fixed]
    u=np.zeros(6*n);u[free]=np.linalg.solve(K[np.ix_(free,free)],f[free])
    res={}
    for (i,j,L,T,kl,idx),(a,b) in zip(store,elems):
        fl=kl@(T@u[idx]);N=fl[0];My1,Mz1,My2,Mz2=fl[4],fl[5],fl[10],fl[11];T1,T2=fl[3],fl[9]
        def sig(My,Mz,Tq,N=N): return abs(N)/Aeff+np.hypot(My,Mz)*(D/2)/Ieff
        res[a+b]=dict(L=L,N=N,M1=float(np.hypot(My1,Mz1)),M2=float(np.hypot(My2,Mz2)),T=float(max(abs(T1),abs(T2))),
                      s1=sig(My1,Mz1,T1),s2=sig(My2,Mz2,T2),tau=abs(max(abs(T1),abs(T2)))*(D/2)/(2*Ieff))
    solve.last=(K@u-f)
    return u[:3],res
if __name__=="__main__":
    for F in [(0,0,-490.5),(-392.4,0,-490.5),(0,588.6,-735.75),(-392.4,588.6,-735.75)]:
        u,r=solve(np.array(F));print(F,"u=",np.round(u,4),"|u|=%.4f"%np.linalg.norm(u))
        for k,v in r.items(): print("  ",k,{a:round(float(b),1) for a,b in v.items()})

def pivot_reaction(F,node='TL'):
    solve(np.array(F));r=solve.last;i=names.index(node);return [float(x) for x in r[6*i:6*i+3]]
