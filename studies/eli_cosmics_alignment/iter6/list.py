import sys
S="/private/tmp/claude-501/s/118996329043/scratchpad/cad/"
import FreeCAD, Import, Part
doc=FreeCAD.newDocument("d"); Import.insert(S+"pack.stp","d")
out=open(S+"list.txt","w")
def w(*a): out.write(" ".join(str(x) for x in a)+"\n")
import json
rows=[]
def walk(o,pl,path):
    if o.isDerivedFrom("App::Link"):
        t=o.getLinkedObject(True); 
        sh=Part.getShape(o); 
    for_=None
for o in doc.Objects:
    w(o.Name,"|",o.Label,"|",o.TypeId,"|",[p.Name for p in o.InList][:4])
w("ROOTS",[ (o.Name,o.Label) for o in doc.RootObjects])
for r in doc.RootObjects:
    sh=Part.getShape(r); w("root",r.Label,"solids",len(sh.Solids),sh.BoundBox)
    for i,s in enumerate(sh.Solids):
        b=s.BoundBox; c=s.CenterOfMass; w("SOLID",i,"vol %.1f"%s.Volume,"box x %.2f..%.2f y %.2f..%.2f z %.2f..%.2f"%(b.XMin,b.XMax,b.YMin,b.YMax,b.ZMin,b.ZMax),"size %.2f %.2f %.2f"%(b.XLength,b.YLength,b.ZLength),"faces",len(s.Faces))
out.close()
