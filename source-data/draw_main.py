"""Draw Figure 1 and the quantitative panel of the graphical abstract."""
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle,PathPatch
from matplotlib.path import Path as MP
from matplotlib.lines import Line2D
q=Path(__file__).resolve().parent
def read(n):
 with (q/(n+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def emit(name):
 for ext in ('pdf','png','svg'):fig.savefig(q/(name+'.'+ext),dpi=425,facecolor='white')
 plt.close(fig)
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'path','font.family':'DejaVu Sans','axes.unicode_minus':False})
ink='#152d48';blue='#165595';orange='#ac471a';muted='#405973';teal='#00796d';light='#d8e1e8'
table=read('Table-1')
eff=read('Matched-effects')
fig=plt.figure(figsize=(7,6.95));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,504),ylim=(500,0));ax.axis('off')
def txt(x,y,s,sz=8,b=False,c=ink,al='left'):
 ax.text(x,y,s,fontsize=sz,ha=al,va='center',color=c,weight='bold' if b else 'normal')
def line(x,y,X,Y,c=light,w=.6,ls='-'):
 ax.plot([x,X],[y,Y],c=c,lw=w,ls=ls,solid_capstyle='round')
def rect(x,y,w,h,c):ax.add_patch(Rectangle((x,y),w,h,fc=c,ec='none'))
def num(t):
 return float(t.split('(')[1].split('%')[0]) if '(' in t else None
txt(6,12,'a   First-pose recovery in 1,396 known pockets',11.4,True)
txt(8,36,'Method',8.3,True,muted);txt(170,36,'Runs',8.3,True,muted,'right');txt(206,36,'Success (%)',8.3,True,muted)
txt(428,36,'Top1',8.4,True,blue,'right');txt(494,36,'Joint',8.4,True,orange,'right')
def scale(n):return 208+(n-40)*5.5
rect(4,46,496,96,'#f2f6fa')
for z in (40,50,60,70):
 x=scale(z);line(x,47,x,214);txt(x,224,str(z),7.3,False,muted,'center')
for i,(name,k) in enumerate([('Apex+ (five generators)',8),('Apex (four generators)',7),('GNINA 32/132',9),('DiffDock-Pocket RL++',10),('Matcha CUDA',3),('KITE2 · native rank',5),('KITE2 · CNN rank',6)]):
 r=table[k];a,b=map(num,list(r.values())[4:6]);y=58+i*24
 txt(8,y,name,8.3,i<3);txt(170,y,'3' if i<4 else '1',8,False,muted,'right')
 if b is not None:
  line(scale(a),y,scale(b),y,'#9daebf',1.45)
  ax.plot(scale(b),y,marker='s',ms=5.1,markeredgewidth=1.2,mfc='white',mec=orange)
 ax.plot(scale(a),y,marker='o',ms=5,mec=blue,mfc=blue)
 txt(428,y,f'{a:.2f}',8.7,i<3,blue,'right');txt(494,y,'—' if b is None else f'{b:.2f}',8.7,i<3,orange,'right')
txt(6,249,'b   Paired differences in Top1 success',11.4,True)
txt(8,271,'Comparison',8,True,muted);txt(188,271,'Percentage points',8,True,muted);txt(495,271,'Difference [95% CI]',8,True,muted,'right')
def xx(v):return 188+v*12.6
for n in (0,3,6,9,12):
 line(xx(n),282,xx(n),381,muted if not n else light,.68,'--' if not n else '-')
 txt(xx(n),392,n,7.4,False,muted,'center')
for i,(name,idx) in enumerate([('Apex+ vs GNINA 32/132',17),('Apex vs GNINA 32/132',19),('Apex+ vs Apex',0),('Apex+ vs RL++',2),('Apex+ vs Matcha · 1 run',10)]):
 r=eff[idx];assert r['metric']=='Top1' and r['contrast']==name.split(' ·')[0]
 v,l,u=[float(r[k]) for k in ('delta_pp','low_pp','high_pp')];y=291+i*20.5
 txt(8,y,name,8.1,False)
 line(xx(l),y,xx(u),y,blue,1.7);ax.plot(xx(v),y,'D',c=blue,ms=4.6)
 txt(495,y,f'+{v:.2f}  [{l:.2f}, {u:.2f}]',8.35,i==0,blue,'right')
txt(6,415,'c   The 270 KITE2 poses ranked first by Apex+ in one run',10.6,True)
k=next(r for r in read('Fig1-source') if r['engine']=='kite2')
c0,c1,c2=map(int,(k['joint'],k['top1'],k['n']));assert (c0,c1,c2)==(207,222,270)
x=8
for n,c in zip([c0,c1-c0,c2-c1],[blue,'#357675',orange]):
 w=n*486/270;rect(x,431,w-.6,17,c);txt(x+w/2,439.5,n,8.6,True,'white','center');x+=w
txt(8,462,'207   ≤2 Å and passed PB22',8,True,blue);txt(202,462,'15   ≤2 Å and failed PB22',8,True,'#276664');txt(494,462,'48   >2 Å',8,True,orange,'right')
txt(8,486,'Of the 222 near-native KITE2 selections, 72 recovered complexes that standard Apex missed.',8.1,False,muted)
emit('Fig1')
# Quantitative panel. All four streams are proportional to the number of paired attempts.
fig=plt.figure(figsize=(8,8*1055/1460));ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,1460),ylim=(1055,0));ax.axis('off')
navy='#21436D';rust='#BD501A';violet='#575292'
def label(x,y,s,sz=30,b=False,al='left'):
 txt(x,y,s,sz*.394,b,'black',al)
bands=read('TOC-BANDS')[0];N=int(bands['n'])
both,go,po,neither=[int(bands[x]) for x in ('both','gnina_only','apexplus_only','neither')]
assert both+go+po+neither==N==4188
label(25,32,'F_Bench     /     KNOWN-POCKET REDOCKING',24,True)
label(25,96,f'Apex+ had {po-go} more Top1 hits than GNINA 32/132',46,True)
label(25,158,'1,396 complexes × 3 seeds    •    4,188 paired attempts    •    Heavy-atom RMSD ≤2 Å',30)
label(317,230,'Top1 success',32,True);label(893,230,'Top1 + 22 PoseBusters checks',31,True)
for i,(r,c) in enumerate(zip(read('TOC-V6-MN5'),[teal,navy,rust])):
 y=304+i*68
 label(25,y,('KITE ' if i<2 else '')+r['method'],31,True)
 for field,x in [('top1',317),('joint',893)]:
  n=int(r[field]);rect(x,y-14,345*n/N,28,c)
  label(x+359,y,f'{n:,}',31,True,'right');label(x+375,y,f'({n/N:.2%})',30)
rect(25,493,1410,2,'black')
label(25,545,'Which method ranked a near-native pose first?',38,True)
label(25,599,'Each band counts paired attempts with the same complex and seed.',28)
def band(x,y,X,Y,h,c):
 k=(X-x)*.47
 pts=[(x,y),(x+k,y),(X-k,Y),(X,Y),(X,Y+h),(X-k,Y+h),(x+k,y+h),(x,y+h),(x,y)]
 ax.add_patch(PathPatch(MP(pts,[1,4,4,4,2,4,4,4,79]),fc=c,ec='none'))
x=243;mid=620;end=968;w=14;u=252/N
agree=both+neither;diff=go+po
def fork(x1,y1,x2,y2,n,c1,c2):
 band(x1+w,y1,x2,y2,u*n,c1);rect(x2,y2,w,u*n,c2)
rect(x,686,w,u*N,navy)
fork(x,686,mid,641,agree,'#B5CAEA',navy)
fork(x,686+u*agree,mid,902,diff,'#C6BFE8',violet)
fork(mid,641,end,627,both,'#B5CAEA',navy)
fork(mid,641+u*both,end,793,neither,'#B5CAEA',navy)
fork(mid,902,end,888,po,'#6EC4B3',teal)
fork(mid,902+u*po,end,973,go,'#EDAD80',rust)
label(25,787,'4,188',47,True);label(25,841,'attempts',33)
label(444,730,f'{agree:,}',37,True,'center');label(444,776,'Same outcome',28,True,'center')
label(477,989,f'{diff:,} different outcomes',31,True,'center')
for y,n,s in [(695,both,'Both hit'),(824,neither,'Both missed'),(905,po,'Apex+ only'),(983,go,'GNINA only')]:
 label(1123,y,f'{n:,}',37,True,'right');label(1150,y,s,32)
emit('Graphical-comparison')
