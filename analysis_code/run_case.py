import sys,json,numpy as np
sys.path.insert(0,'/home/claude/workC/cad')
import run_fea
step,h,tag=sys.argv[1],float(sys.argv[2]),sys.argv[3]
import params;cases=params.CASES
X,c,q,fx,ld,out,tt,ts=run_fea.run(step,h,cases=cases)
res={"tag":tag,"h":h,"nodes":len(X),"elems":len(c),"minSICN":float(q.min()) if q is not None else None,"meanSICN":float(q.mean()) if q is not None else None,"time":tt,"cases":[]}
for k,(u,vm,s,um) in enumerate(out):
    # exclude 6mm zone near fixed/load patches for "representative" stress
    near=np.zeros(len(X),bool)
    for xc in (99.6,-99.6):
        near|=(abs(X[:,0]-xc)<=41)&(np.hypot(X[:,1]-300,X[:,2])<30)
    near|=(X[:,1]<31)
    res["cases"].append({"umax":float(um.max()),"vm_max":float(vm.max()),"vm_max_excl":float(vm[~near].max()),"vm_p995":float(np.percentile(vm,99.5)),"loc_vm":X[np.argmax(vm)].tolist(),"loc_u":X[np.argmax(um)].tolist(),"loc_vm_excl":X[~near][np.argmax(vm[~near])].tolist()})
np.savez_compressed(f"res_{tag}.npz",X=X,c=c,fixed=fx,load=ld,u=np.array([o[0] for o in out]),vm=np.array([o[1] for o in out]),um=np.array([o[3] for o in out]))
json.dump(res,open(f"res_{tag}.json","w"),indent=1)
print(json.dumps(res))
