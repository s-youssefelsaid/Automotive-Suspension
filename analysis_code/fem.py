import numpy as np, gmsh, scipy.sparse as sp, scipy.sparse.linalg as spla, time, sys, json
def mesh_step(step, h, out=None, hmin=None):
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal",0)
    gmsh.clear(); gmsh.model.add("m")
    gmsh.model.occ.importShapes(step); gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMax",h); gmsh.option.setNumber("Mesh.MeshSizeMin",h*0.5)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature",12)
    gmsh.option.setNumber("Mesh.Algorithm3D",1)
    gmsh.model.mesh.generate(3); gmsh.model.mesh.setOrder(2)
    tags,xyz,_=gmsh.model.mesh.getNodes()
    xyz=xyz.reshape(-1,3); idx={int(t):i for i,t in enumerate(tags)}
    et,etags,en=gmsh.model.mesh.getElements(3)
    k=list(et).index(11); conn=np.array(en[k],dtype=int).reshape(-1,10)
    conn=np.vectorize(idx.get)(conn)
    q=None
    try:
        eltags=etags[k]; q=gmsh.model.mesh.getElementQualities(eltags.tolist(),"minSICN")
        q=np.array(q)
    except Exception as e: pass
    if out: gmsh.write(out)
    gmsh.finalize()
    return xyz,conn,q
def shape(L):  # L: (4,) barycentric -> N(10), dN/dL (10,4)
    L1,L2,L3,L4=L
    N=np.array([L1*(2*L1-1),L2*(2*L2-1),L3*(2*L3-1),L4*(2*L4-1),4*L1*L2,4*L2*L3,4*L3*L1,4*L4*L1,4*L4*L3,4*L4*L2])
    d=np.zeros((10,4))
    d[0,0]=4*L1-1;d[1,1]=4*L2-1;d[2,2]=4*L3-1;d[3,3]=4*L4-1
    d[4]=[4*L2,4*L1,0,0];d[5]=[0,4*L3,4*L2,0];d[6]=[4*L3,0,4*L1,0]
    d[7]=[4*L4,0,0,4*L1];d[8]=[0,0,4*L4,4*L3];d[9]=[0,4*L4,0,4*L2]
    return N,d
def Dmat(E,nu):
    l=E*nu/((1+nu)*(1-2*nu));m=E/(2*(1+nu))
    D=np.zeros((6,6));D[:3,:3]=l;D[range(3),range(3)]+=2*m;D[3,3]=D[4,4]=D[5,5]=m;return D
def Bmats(X,conn,Lpt):
    N,dL=shape(Lpt)
    xe=X[conn]  # (ne,10,3)
    # jacobian: dx/dLi minus last (use L1..L3 independent, L4=1-..)
    dN=dL[:,:3]-dL[:,[3]]   # (10,3) derivative wrt L1..L3
    J=np.einsum('na,eni->eai',dN,xe)  # (ne,3,3) J[a,i]=dx_i/dL_a
    detJ=np.linalg.det(J); Ji=np.linalg.inv(J)
    dNdx=np.einsum('eia,na->eni',Ji,dN)  # (ne,10,3)
    ne=conn.shape[0]; B=np.zeros((ne,6,30))
    for n in range(10):
        gx,gy,gz=dNdx[:,n,0],dNdx[:,n,1],dNdx[:,n,2]
        B[:,0,3*n]=gx;B[:,1,3*n+1]=gy;B[:,2,3*n+2]=gz
        B[:,3,3*n]=gy;B[:,3,3*n+1]=gx
        B[:,4,3*n+1]=gz;B[:,4,3*n+2]=gy
        B[:,5,3*n]=gz;B[:,5,3*n+2]=gx
    return B,detJ
def solve(X,conn,E,nu,fixed_nodes,loadcases):
    """loadcases: list of lists of (node,force3). returns list of u, plus K"""
    ne=len(conn);nn=len(X);D=Dmat(E,nu)
    a,b=0.5854101966249685,0.1381966011250105
    gp=[(a,b,b,b),(b,a,b,b),(b,b,a,b),(b,b,b,a)]
    Ke=np.zeros((ne,30,30))
    for g in gp:
        B,detJ=Bmats(X,conn,np.array(g))
        w=(detJ/6.0)/4.0
        Ke+=np.einsum('eki,kl,elj->eij',B,D,B)*w[:,None,None]
    dof=(conn[:,:,None]*3+np.arange(3)).reshape(ne,30)
    I=np.repeat(dof[:,:,None],30,2).ravel();Jc=np.repeat(dof[:,None,:],30,1).ravel()
    K=sp.csr_matrix((Ke.ravel(),(I,Jc)),shape=(3*nn,3*nn))
    fixd=np.unique((np.array(fixed_nodes)[:,None]*3+np.arange(3)).ravel())
    used=np.zeros(nn,bool);used[conn.ravel()]=True
    free=np.setdiff1d(np.arange(3*nn),fixd)
    free=free[used[free//3]]
    Kff=K[free][:,free].tocsc()
    t=time.time()
    lu=spla.splu(Kff)
    us=[];fs=[]
    for lc in loadcases:
        f=np.zeros(3*nn)
        for nid,v in lc: f[3*nid:3*nid+3]+=v
        u=np.zeros(3*nn);u[free]=lu.solve(f[free]);us.append(u);fs.append(f)
    return us,fs,K,time.time()-t
def stresses(X,conn,u,E,nu):
    D=Dmat(E,nu);ne=len(conn)
    ue=u[(conn[:,:,None]*3+np.arange(3)).reshape(ne,30)]
    # nodal stress at element nodes (natural coords)
    nodesL=np.array([[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[.5,.5,0,0],[0,.5,.5,0],[.5,0,.5,0],[.5,0,0,.5],[0,0,.5,.5],[0,.5,0,.5]],float)
    nn=len(X);acc=np.zeros((nn,6));cnt=np.zeros(nn)
    for k,Lp in enumerate(nodesL):
        B,_=Bmats(X,conn,Lp)
        s=np.einsum('ij,ejk,ek->ei',D,B,ue)
        np.add.at(acc,conn[:,k],s);np.add.at(cnt,conn[:,k],1)
    s=acc/np.maximum(cnt,1)[:,None]
    vm=np.sqrt(0.5*((s[:,0]-s[:,1])**2+(s[:,1]-s[:,2])**2+(s[:,2]-s[:,0])**2)+3*(s[:,3]**2+s[:,4]**2+s[:,5]**2))
    return vm,s
