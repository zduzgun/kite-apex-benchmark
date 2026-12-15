"""Draw the three plates that require new composition; all units are final points."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import colors as mc, pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT/"Torsion-panels.json").read_bytes())
ROWS = DATA["methods"]
KNOWN = ["apex","apex_plus","rlpp","gnina","matcha"]
BLIND = ["boltz2","blind_apex","diffdock_l"]
NAME = dict(zip(KNOWN+BLIND,["Standard Apex","Apex+","DiffDock-Pocket RL++","GNINA 32/132","Matcha CUDA","Boltz-2","Blind Apex","DiffDock-L"]))
INK="#19283F"; MUTED="#47566C"; BLUE="#24529E"; COPPER="#AA5125"; TEAL="#086D74"; PURPLE="#635795"
GRID="#D6DCE4"; GAP="#DFC5B5"; LIGHT="#ECF0F4"
matplotlib.rcParams.update({"font.family":"DejaVu Sans","pdf.fonttype":42,"font.size":6.6,"axes.labelsize":6.8,
    "text.color":INK,"axes.labelcolor":INK,"axes.edgecolor":MUTED,"axes.linewidth":.55,"axes.facecolor":"white",
    "figure.facecolor":"white","xtick.color":MUTED,"ytick.color":MUTED,"xtick.labelsize":6.1,"ytick.labelsize":6.1,
    "xtick.major.width":.55,"ytick.major.width":.55,"lines.linewidth":.85,"lines.markeredgewidth":.65,
    "xtick.major.size":2.4,"ytick.major.size":2.4,"axes.unicode_minus":False,"savefig.facecolor":"white"})

class Plate:
    def __init__(self,height):
        self.h=height
        self.f=plt.figure(figsize=(7,height/72))
    def text(self,x,y,txt,size=6.8,**kw):
        self.f.text(x/504,1-y/self.h,txt,fontsize=size,va="center",**kw)
    def heading(self,x,y,key,name):
        self.text(x,y,key,9,weight="bold")
        self.text(x+12,y,name,8.1,weight="bold")
    def ax(self,x,y,w,h):
        a=self.f.add_axes([x/504,1-(y+h)/self.h,w/504,h/self.h])
        a.spines[["top","right"]].set_visible(False)
        a.set_axisbelow(True)
        return a
    def line(self,x1,y1,x2,y2,color=GRID,lw=.55,**kw):
        self.f.add_artist(Line2D([x1/504,x2/504],[1-y1/self.h,1-y2/self.h],transform=self.f.transFigure,
                                 color=color,lw=lw,**kw))
    def box(self,x,y,w,h,color,edge="none"):
        self.f.add_artist(Rectangle((x/504,1-(y+h)/self.h),w/504,h/self.h,transform=self.f.transFigure,
                                   facecolor=color,edgecolor=edge,lw=.55,zorder=0))
    def save(self,path):
        for ext in ("pdf","png","svg"): self.f.savefig(path.with_suffix("."+ext),dpi=450)
        plt.close(self.f)

def grid(ax,axis="y"):
    ax.grid(axis=axis,color=GRID,linewidth=.5)

def metric_key(p):
    for x,color,marker,style,label in [(9,TEAL,"o","-","Top1 RMSD ≤2 Å"),(140,BLUE,"s","--","Same pose passes PB22")]:
        p.line(x,27,x+15,27,color,.85,linestyle=style,marker=marker,markevery=[1],markersize=3,
               markerfacecolor="white" if marker=="s" else color)
        p.text(x+21,27,label,6.4)

def near_panel(p,x,ids):
    rows_name={"apex":"Standard\nApex","gnina":"GNINA\n32/132","rlpp":"DiffDock-\nPocket RL++"}
    p.text(x+65,45,"Success (%)",5.9,color=MUTED)
    p.text(x+210,45,"Overall",5.9,color=MUTED,ha="center")
    for i,k in enumerate(ids):
        top=54+i*37
        a=p.ax(x+65,top,118,24)
        r=ROWS[k];xx=np.arange(6);first=[b["top1_pct"] for b in r["bands"]]; joint=[b["joint_pct"] for b in r["bands"]]
        a.fill_between(xx,joint,first,color=GAP,linewidth=0,edgecolor="none")
        a.plot(xx,first,"o-",c=TEAL,ms=2.6,lw=.92)
        a.plot(xx,joint,"s--",c=BLUE,ms=2.1,mfc="white",lw=.84)
        a.set(xlim=(-.2,5.2),ylim=(0,90),yticks=[0,40,80])
        a.set_xticks(xx,DATA["bands"] if i==len(ids)-1 else [""]*6)
        a.tick_params(pad=1.4,labelsize=5.5)
        grid(a)
        p.text(x,top+11,rows_name.get(k,NAME[k]),6.6,weight="bold")
        p.text(x+209,top+5,f"{r['top1_pct']:.1f}%",6.9,color=TEAL,ha="center",weight="bold")
        p.text(x+209,top+16,f"{r['joint_pct']:.1f}%",6.6,color=BLUE,ha="center")

def relationship(p,x,ids):
    known=ids==KNOWN
    a=p.ax(x+37,326,179,75)
    xlim,ylim,xt,yt,levels,labelx=(
        ((55,70),(93.8,98),[56,60,64,68],[94,95,96,97,98],[55,60,65],[56.6,61.6,66.8]) if known else
        ((24,59),(30,103),[25,35,45,55],[40,60,80,100],[15,30,45],[41,37,49]))
    a.set(xlim=xlim,ylim=ylim,xticks=xt,yticks=yt,xlabel="Near first pose (%)",ylabel="PB22 pass among\nnear first poses (%)")
    a.tick_params(pad=2)
    for level,anchor in zip(levels,labelx):
        xx=np.linspace(*xlim,600);yy=100*level/xx;keep=(yy>=ylim[0])&(yy<=ylim[1])
        a.plot(xx[keep],yy[keep],linestyle=(0,(1.6,2.0)),lw=.6,c="#8996A6",zorder=0)
        a.annotate(f"{level}%",(anchor,100*level/anchor),xytext=(1,1),textcoords="offset points",fontsize=5.6,
                   color=MUTED,bbox=dict(fc="white",ec="none",pad=.05))
    offsets={"apex":(3,-6),"apex_plus":(-3,-7),"rlpp":(2,-6),"gnina":(2,5),"matcha":(2,5),
             "boltz2":(-3,6),"blind_apex":(4,5),"diffdock_l":(3,5)}
    labels={"apex":"Apex","rlpp":"RL++","gnina":"GNINA","matcha":"Matcha"}
    for k in ids:
        row=ROWS[k]; xx,yy=row["top1_pct"],row["conditional_pb22_pct"];dx,dy=offsets[k]
        a.plot(xx,yy,marker="o" if known else "s",ms=3.5,color=BLUE if known else COPPER,lw=0,linestyle="none")
        a.annotate(labels.get(k,NAME[k]),(xx,yy),(dx,dy),textcoords="offset points",fontsize=6.15,
                   ha="left" if dx>=0 else "right",va="center",bbox=dict(fc="white",ec="none",pad=.08))

def figure1(path):
    p=Plate(460)
    p.heading(8,11,"a","Known pocket · 1,396 complexes")
    p.heading(260,11,"b","Blind evaluation · 1,512 complexes")
    metric_key(p)
    near_panel(p,8,KNOWN);near_panel(p,260,BLIND)
    p.heading(260,184,"c","Near first poses passing PB22")
    a=p.ax(323,195,144,39)
    for i,k in enumerate(BLIND):
        v=ROWS[k]["conditional_pb22_pct"]
        a.barh(2-i,v,height=.54,color=[BLUE,TEAL,PURPLE][i],edgecolor="none")
        a.text(v+1.6,2-i,f"{v:.1f}",va="center",fontsize=6.3)
    a.set(xlim=(0,110),xticks=[0,50,100],yticks=[2,1,0],yticklabels=[NAME[k] for k in BLIND],xlabel="Conditional pass rate (%)")
    grid(a,"x");a.tick_params(pad=1.5)
    p.text(12,253,"PDBQT active torsions per ligand",6.2,color=MUTED)
    p.text(12,267,"Band sizes (a)   137 / 398 / 285 / 349 / 99 / 128",6,color=MUTED)
    p.text(260,267,"Band sizes (b)   152 / 435 / 316 / 368 / 105 / 135",6,color=MUTED)
    p.line(8,279,496,279)
    p.heading(8,293,"d","Known-pocket docking")
    p.heading(260,293,"e","Blind docking and co-folding")
    p.text(8,307,"Three seeds per method except Matcha (one run).",5.85,color=MUTED)
    p.text(260,307,"Boltz-2 uses the highest confidence across three seeds.",5.85,color=MUTED)
    relationship(p,8,KNOWN);relationship(p,260,BLIND)
    p.text(8,442,"Dotted contours indicate joint success. Panels d and e use protocol-specific axis ranges.",6.25,color=MUTED)
    p.save(path)

def readable(fill):
    rgb=np.array(mc.to_rgb(fill));lin=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4)
    y=lin@np.array([.2126,.7152,.0722]);dark=np.array(mc.to_rgb(INK));dl=np.where(dark<=.04045,dark/12.92,((dark+.055)/1.055)**2.4)
    return "white" if 1.05/(y+.05)>(y+.05)/(dl@np.array([.2126,.7152,.0722])+.05) else INK

def heatmap(path):
    p=Plate(278);p.text(10,13,"Joint success across ligand torsion bands",9.5,weight="bold")
    p.text(10,29,"Percentage of all attempts in each band meeting both the 2 Å RMSD threshold and PB22 for the same first pose.",6.9)
    centers=np.linspace(151,472,7);p.text(10,51,"PDBQT active torsions",6.8,weight="bold")
    for xc,title in zip(centers,DATA["bands"]+["All"]):p.text(xc,51,title,7,weight="bold",ha="center")
    for ids,where,yn,n0 in [(KNOWN,"known",72,1396),(BLIND,"blind",187,1512)]:
        p.text(10,yn,("Known pocket" if ids==KNOWN else "Blind / co-folding")+" · n",6.8,weight="bold")
        for xc,v in zip(centers,DATA["sizes"][where]+[n0]):p.text(xc,yn,f"{v:,}",6.5,color=MUTED,ha="center")
        for i,k in enumerate(ids):
            r=ROWS[k];y=yn+17+i*16.5;p.text(10,y,NAME[k]+(" ×3" if ids==KNOWN and k!="matcha" else ""),6.7)
            vals=[b["joint_pct"] for b in r["bands"]]+[r["joint_pct"]]
            for j,(xc,v,fill) in enumerate(zip(centers,vals,[mc.to_hex(mc.LinearSegmentedColormap.from_list("joint",["#F1F5F8","#CFDBEB","#264E8A"])(np.clip((v-15)/58,0.,1.))) for v in vals])):
                p.box(xc-25,y-6.8,50,13.6,fill,edge=MUTED if j==6 else "none")
                p.text(xc,y,f"{v:.1f}",6.9,ha="center",color=readable(fill),weight="bold" if j==6 else "normal")
    p.text(10,264,"n counts distinct complexes. One blind complex (9GC7) contributes only to the overall column.",6.25,color=MUTED)
    p.save(path)


figure1(ROOT/"FigS4")
heatmap(ROOT/"FigS2")
