import cadquery as cq, math, sys
sys.path.insert(0,'/home/claude/workC/cad')
# ---- design dimensions (mm) ----
TUBE_ID=20.5; TUBE_OD=26.9; TUBE_L=70.0
TAB_T=10.0; TAB_HOLE=20.5; GAP=1.0
SLV_ID=8.4; SLV_OD=14.0; SLV_SPIG=20.4; SLV_CEN=TUBE_L+2*GAP; SLV_L=SLV_CEN+2*TAB_T
BSH_OD=20.6; BSH_ID=14.1; BSH_L=TUBE_L
def sleeve():
    # axis along X, centred at origin
    c=cq.Workplane("YZ").circle(SLV_OD/2).extrude(SLV_CEN).translate((-SLV_CEN/2,0,0))
    s1=cq.Workplane("YZ").circle(SLV_SPIG/2).extrude(TAB_T).translate((SLV_CEN/2,0,0))
    s2=cq.Workplane("YZ").circle(SLV_SPIG/2).extrude(TAB_T).translate((-SLV_CEN/2-TAB_T,0,0))
    b=c.union(s1).union(s2)
    bore=cq.Workplane("YZ").circle(SLV_ID/2).extrude(SLV_L).translate((-SLV_L/2,0,0))
    return b.cut(bore)
def bushing():
    o=cq.Workplane("YZ").circle(BSH_OD/2).extrude(BSH_L).translate((-BSH_L/2,0,0))
    i=cq.Workplane("YZ").circle(BSH_ID/2).extrude(BSH_L).translate((-BSH_L/2,0,0))
    return o.cut(i)
def pivot_tube():
    o=cq.Workplane("YZ").circle(TUBE_OD/2).extrude(TUBE_L).translate((-TUBE_L/2,0,0))
    i=cq.Workplane("YZ").circle(TUBE_ID/2).extrude(TUBE_L).translate((-TUBE_L/2,0,0))
    return o.cut(i)
def tab(side):
    x=side*(TUBE_L/2+GAP+TAB_T/2)
    t=cq.Workplane("YZ").rect(40,60).extrude(TAB_T).translate((x-TAB_T/2,0,-10))
    h=cq.Workplane("YZ").circle(TAB_HOLE/2).extrude(TAB_T).translate((x-TAB_T/2,0,0))
    return t.cut(h)
def bolt():
    L=SLV_L+2*3+2*1.6+6.5  # + washers & nut allowance
    sh=cq.Workplane("YZ").circle(4.0).extrude(L).translate((-SLV_L/2-4-1.6,0,0))
    head=cq.Workplane("YZ").polygon(6,13.0).extrude(5.3).translate((-SLV_L/2-4-1.6-5.3,0,0))
    return sh.union(head)
def nut():
    n=cq.Workplane("YZ").polygon(6,13.0).extrude(6.8).translate((SLV_L/2+1.6,0,0))
    return n.cut(cq.Workplane("YZ").circle(4.0).extrude(6.8).translate((SLV_L/2+1.6,0,0)))
def washer(side):
    x=side*(SLV_L/2)
    w=cq.Workplane("YZ").circle(8.0).circle(4.2).extrude(1.6)
    return w.translate((x if side>0 else x-1.6,0,0))
if __name__=="__main__":
    for n,f in [("sleeve",sleeve),("bushing",bushing)]:
        cq.exporters.export(f(),f"/home/claude/outC/CAD/{n}.step"); print(n,f().val().Volume())
    asm=cq.Assembly()
    asm.add(pivot_tube(),name="arm_pivot_tube",color=cq.Color(0.55,0.58,0.62))
    asm.add(bushing(),name="HDPE_bushing",color=cq.Color(0.95,0.85,0.2))
    asm.add(sleeve(),name="steel_sleeve",color=cq.Color(0.3,0.45,0.75))
    asm.add(tab(1),name="bracket_tab_R",color=cq.Color(0.6,0.6,0.6)); asm.add(tab(-1),name="bracket_tab_L",color=cq.Color(0.6,0.6,0.6))
    asm.add(bolt(),name="bolt_M8x1_12_9",color=cq.Color(0.2,0.2,0.2)); asm.add(nut(),name="nut_M8",color=cq.Color(0.2,0.2,0.2))
    asm.add(washer(1),name="washer_R",color=cq.Color(0.7,0.7,0.7)); asm.add(washer(-1),name="washer_L",color=cq.Color(0.7,0.7,0.7))
    asm.save("/home/claude/outC/CAD/pivot_assembly.step")
    print("ok")
