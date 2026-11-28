import cadquery as cq, math
OD,T=26.9,3.2; R=OD/2; r=R-T
SEAM=0.0
def tube(p0,p1,od=OD,t=T):
    p0=cq.Vector(*p0);p1=cq.Vector(*p1);d=p1-p0;L=d.Length
    n=d.normalized(); x0=cq.Vector(0,0,1)
    x0=x0.rotateAbout(cq.Vector(0,0,0),n,math.degrees(SEAM)) if False else cq.Vector(0,0,1)
    c,s_=math.cos(SEAM),math.sin(SEAM)
    xd=x0*c+n.cross(x0)*s_+n*(n.dot(x0))*(1-c)
    pl=cq.Plane(origin=p0,xDir=xd,normal=n)
    o=cq.Workplane(pl).circle(od/2).extrude(L)
    i=cq.Workplane(pl).circle(od/2-t).extrude(L)
    return o,i
# geometry from Parasolid (mm): z=0 plane, y along arm, pivots along x at y=300
apex=(0,59.54,0); tipR=(99.6,300,0); tipL=(-99.6,300,0)
pivR=((64.6,300,0),(134.6,300,0)); pivL=((-134.6,300,0),(-64.6,300,0))
stub=((0,0,0),(0,108.06,0))
braceR=(33.1,139.45,0); braceL=(-33.1,139.45,0)
def build(diagOD=OD,diagT=T,stubEnd=108.06,pivOD=OD):
    S=lambda w:w.val()
    pt=(pivOD-20.5)/2
    P={k:tube(*v,od=pivOD,t=pt) for k,v in [('pivR',pivR),('pivL',pivL)]}
    P['stub']=tube((0,0,0),(0,stubEnd,0))
    dR=tube(apex,tipR,diagOD,diagT); dL=tube(apex,tipL,diagOD,diagT); br=tube(braceR,braceL)
    outers=[S(P['pivR'][0]),S(P['pivL'][0]),S(P['stub'][0]),S(dR[0]),S(dL[0]),S(br[0])]
    body=outers[0]
    for o in outers[1:]: body=body.fuse(o)
    thru=[S(P['pivR'][0]),S(P['pivL'][0]),S(P['stub'][0])]
    bores=[S(P['pivR'][1]),S(P['pivL'][1]),S(P['stub'][1])]
    for d in (dR,dL):
        b=S(d[1])
        for t in thru: b=b.cut(t)
        bores.append(b)
    b=S(br[1])
    for d in (dR,dL): b=b.cut(S(d[0]))
    bores.append(b)
    cav=bores[0]
    for b in bores[1:]: cav=cav.fuse(b)
    res=body.cut(cav).clean()
    return cq.Workplane("XY").newObject([res])
if __name__=="__main__":
    b=build()
    v=b.val().Volume(); print("volume mm3",v, "SW 187872")
    bb=b.val().BoundingBox(); print(bb.xmin,bb.xmax,bb.ymin,bb.ymax,bb.zmin,bb.zmax)
    cq.exporters.export(b,"/home/claude/workC/cad/lower_arm_reconstructed.step")
