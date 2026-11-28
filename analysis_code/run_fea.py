import sys,math,time,json
sys.path.insert(0,'/home/claude/workC/cad')
import numpy as np,fem
def prep(step,h):
    X,c,q=fem.mesh_step(step,h); return X,c,q
def sets(X,c):
    used=np.unique(c.ravel())
    # pivot bores
    fixed=[]
    for xc in (99.6,-99.6):
        r=np.hypot(X[:,1]-300,X[:,2])
        m=(abs(X[:,0]-xc)<=35.01)&(abs(r-10.25)<0.35)
        fixed+=list(np.where(m)[0])
    r=np.hypot(X[:,0],X[:,2])
    load=np.where((abs(r-10.25)<0.35)&(X[:,1]<=25.0)&(X[:,1]>=-0.01))[0]
    return np.array(sorted(set(fixed))),load
def run(step,h,E=210e9*1e-6,nu=0.3,cases=None):
    # units: mm, N, MPa -> E in MPa=210000
    t0=time.time();X,c,q=prep(step,h)
    fixed,load=sets(X,c)
    lcs=[]
    for F in cases:
        lcs.append([(n,np.array(F)/len(load)) for n in load])
    us,fs,K,ts=fem.solve(X,c,210000.0,nu,fixed,lcs)
    out=[]
    for u in us:
        vm,s=fem.stresses(X,c,u,210000.0,nu)
        um=np.linalg.norm(u.reshape(-1,3),axis=1)
        out.append((u,vm,s,um))
    return X,c,q,fixed,load,out,time.time()-t0,ts
if __name__=="__main__":
    h=float(sys.argv[1]);step=sys.argv[2]
    cases=[(0,0,-490.5),(-392.4,0,-490.5),(0,588.6,-735.75),(-392.4,588.6,-735.75)]
    X,c,q,fx,ld,out,tt,ts=run(step,h,cases=cases)
    print("h",h,"nodes",len(X),"elems",len(c),"fixed",len(fx),"load",len(ld),"time",round(tt,1),round(ts,1),"minSICN",None if q is None else round(q.min(),3))
    for k,(u,vm,s,um) in enumerate(out):
        print(k,"umax %.4f mm vm_max %.1f MPa  vm_p99.5 %.1f"%(um.max(),vm.max(),np.percentile(vm,99.5)))
