### the user's recipe (chi2/dof<3, leave-one-out) with the CAD map, config FR-4, 5 um in both directions
from opt import *
import boards
L=[boards.layers(i) for i in range(NT)]; old=list(C); R=18.4; new=[boards.cov(i,l,R,R) for i,l in enumerate(L)]; e5=const(.005,.005)
for nm,xy,e,p,c_,s in (("NOW",rawXY,cur,1100,old,0),("5 um, config map, p1100",rawXY,e5,1100,old,0),("5 um, CAD map, p1100",rawXY,e5,1100,new,0),("5 um, CAD map, p1500",rawXY,e5,1500,new,0),("5 um, CAD map, p2000",rawXY,e5,2000,new,0),("5 um, CAD map, p2400",rawXY,e5,2400,new,1),
    ("proper err, CAD map, p2400",rawXY,cur,2400,new,0),("bow, 5 um, CAD map, p1500",Q,e5,1500,new,0),("bow, 5 um, CAD map, p2000",Q,e5,2000,new,0),("bow, 5 um, CAD map, p2400",Q,e5,2400,new,1),("bow, 5 um, CAD map, p3000",Q,e5,3000,new,0)):
    C[:]=c_; rep(nm,xy,e,th2*(1100/p)**2,bool(s))
