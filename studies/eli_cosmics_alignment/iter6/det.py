S="/private/tmp/claude-501/s/118996329043/scratchpad/cad/"
import FreeCAD, Import, Part
doc=FreeCAD.newDocument("d"); Import.insert(S+"pack.stp","d")
out=open(S+"det.txt","w")
w=lambda *a: out.write(" ".join(str(x) for x in a)+"\n")
def gp(o):
    return o.getGlobalPlacement() if hasattr(o,"getGlobalPlacement") else o.Placement
for o in doc.Objects:
    if hasattr(o,"Shape") and o.TypeId.startswith("Part::Feature") and o.Shape.Solids:
        b=o.Shape.copy(); b.Placement=gp(o); bb=b.BoundBox
        w("OBJ",o.Name,"|",o.Label,"| par",[p.Label for p in o.InList],"| box x %.2f..%.2f y %.2f..%.2f z %.2f..%.2f"%(bb.XMin,bb.XMax,bb.YMin,bb.YMax,bb.ZMin,bb.ZMax),"vol %.1f"%b.Volume)
root=Part.getShape(doc.RootObjects[0]); sol=root.Solids
for i in (115,116):
    w("=== faces of solid",i)
    for f in sol[i].Faces:
        b=f.BoundBox; t=f.Surface.TypeId.split("Geom")[-1]
        w(t,"x %.2f..%.2f y %.3f..%.3f z %.2f..%.2f area %.1f"%(b.XMin,b.XMax,b.YMin,b.YMax,b.ZMin,b.ZMax,f.Area))
out.close()
